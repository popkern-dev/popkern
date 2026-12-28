//! Stage 3: Classify face fragments as inside/outside/on-boundary.
//!
//! Uses multi-ray point-in-solid voting to determine the spatial relationship
//! of each face fragment to the opposite solid. Each ray is cast from a sample
//! point on the fragment, and transversal crossings with the solid's faces are
//! counted. Odd crossings indicate inside, even indicate outside.

use popkern_core::{
    answer::Answer,
    geometry::{
        Point3, Vec3,
        curve::CurveGeometry,
        intersection::{SurfaceCurveIntersection, surface_subdivision::Aabb},
        surface::{SurfaceEval, SurfaceGeometry},
    },
    tolerance::Tolerance,
    topology::{BRep, FaceHandle},
};

use crate::classify_uv_loops::{hit_inside_inner_loop, hit_inside_outer_loop};
use crate::error::PointClassification;

// ---------------------------------------------------------------------------
// 1. Ray-AABB intersection (slab test)
// ---------------------------------------------------------------------------

/// Test whether a ray intersects an axis-aligned bounding box using the slab method.
///
/// Returns `true` if the ray `origin + t * direction` (for t >= 0) passes through
/// or touches `aabb`. Handles axis-aligned rays (direction component = 0) correctly.
fn ray_intersects_aabb(origin: &Point3, direction: &Vec3, aabb: &Aabb) -> bool {
    let mut t_min = f64::NEG_INFINITY;
    let mut t_max = f64::INFINITY;

    let axes = [
        (origin.x, direction.x, aabb.min.x, aabb.max.x),
        (origin.y, direction.y, aabb.min.y, aabb.max.y),
        (origin.z, direction.z, aabb.min.z, aabb.max.z),
    ];

    for (o, d, bmin, bmax) in axes {
        if d.abs() < 1e-15 {
            // Ray is parallel to this slab — miss if origin outside.
            // (1e-15: numerical floor, no tolerance in scope)
            if o < bmin || o > bmax {
                return false;
            }
        } else {
            let inv_d = 1.0 / d;
            let mut t1 = (bmin - o) * inv_d;
            let mut t2 = (bmax - o) * inv_d;
            if t1 > t2 {
                std::mem::swap(&mut t1, &mut t2);
            }
            t_min = t_min.max(t1);
            t_max = t_max.min(t2);
            if t_min > t_max {
                return false;
            }
        }
    }

    // Ray hits if the exit is at t >= 0.
    t_max >= 0.0_f64.max(t_min)
}

// ---------------------------------------------------------------------------
// 2. Face vertex bounding range helper
// ---------------------------------------------------------------------------

/// Compute a finite UV bounding range for a face by examining its vertex
/// positions projected onto the surface parameter space.
///
/// For infinite-range surfaces (planes), projects face loop vertices onto
/// the surface's u/v axes to determine a finite bounding rectangle with
/// generous padding. Returns the surface's own parameter range if it is
/// already finite.
fn face_parameter_range(brep: &BRep, face_handle: FaceHandle) -> UvWindow {
    let face = &brep.faces[face_handle];
    let surface_on_face = match face.surface.as_ref() {
        Some(s) => s,
        None => return ((-10.0, 10.0), (-10.0, 10.0)),
    };
    let ((u_min, u_max), (v_min, v_max)) = surface_on_face.geometry.parameter_range();

    // If both ranges are finite, use them directly.
    if u_min.is_finite() && u_max.is_finite() && v_min.is_finite() && v_max.is_finite() {
        return ((u_min, u_max), (v_min, v_max));
    }

    // For infinite surfaces (planes), project boundary SAMPLE
    // positions (vertices + edge-curve samples) onto the surface's
    // u/v axes. Vertex-only projection collapses to a point for a
    // face bounded by a closed rim — a cylinder cap has ONE vertex —
    // so ray classification never counted cap crossings and every
    // point below such a body classified Inside via the lone wall
    // crossing (measured: (12, 0, −0.5) under a Ø70 cylinder).
    // Vertex positions bound the box for ordinary faces — for the
    // ray-crossing counter the box acts as the face-trim proxy, so a
    // WIDER box creates phantom crossings (measured: curve-sampling
    // every face broke disjoint-cube CSG). Only faces whose vertex
    // polygon is degenerate (closed rims: a cylinder cap has ONE
    // vertex) need curve samples — without them their box collapses
    // to the seam point and cap crossings never count (a point below
    // such a body classified Inside via the lone wall crossing).
    let mut positions = face_vertex_positions(brep, face_handle);
    if positions.len() < 3 {
        positions = brep.face_outer_loop_sample_positions(face_handle, 8);
    } else if surface_on_face.geometry.is_plane() {
        // A plane's curved rim bulges past its vertices: a disc foot
        // whose loop carries only a boss notch's corners windowed v
        // to [1.8, 17] while the disc spans 120, a ray's crossing of
        // the foot was never searched, and a point below the foot read
        // Inside (PK-752). The exact in-plane extents of each edge are
        // the face's own box: no wider than the face (straight edges
        // add nothing), so the phantom-crossing hazard of a padded box
        // does not return.
        positions = crate::intersect_edge_face_coincident::trim_box_positions(brep, face_handle);
    }
    if positions.is_empty() {
        return ((-100.0, 100.0), (-100.0, 100.0));
    }

    // Extract plane origin and axes for projection.
    let (plane_origin, u_axis, v_axis) = match &surface_on_face.geometry {
        SurfaceGeometry::Plane {
            origin,
            u_axis,
            v_axis,
            ..
        } => (*origin, *u_axis, *v_axis),
        cone @ SurfaceGeometry::Cone { .. } => {
            // A cone's window must be built in its OWN chart: the
            // Cartesian ±100 default made ray classification blind
            // to every cone-walled solid — a drafted frustum's chart
            // puts v (distance from apex) at |apex offset| ≈
            // r/tan(half-angle), far outside any fixed box, so every
            // wall hit was filtered and interior points classified
            // Outside (measured: the stand-class countersink kept
            // the inside-tool wall band and minted duplicate cone
            // boundary edges, PK-166). Scoped to cones: cylinders
            // keep the historical window — they carry their own
            // exact angular hit gate downstream, and the tuned
            // star-socket/seat fixtures regressed under a
            // face-derived window (measured: 256 mesh opens).
            return popkern_core::geometry::uv_projection::bounded_parameter_range(
                &positions, cone,
            );
        }
        SurfaceGeometry::Cylinder { origin, axis, .. } => {
            // The historical ±100 window, WIDENED (never narrowed) to
            // the face's own axial extent (PK-707): a cylinder reaching
            // past |v| = 100 had every hit beyond it filtered, so points
            // inside a long bore classified Outside (measured: a 300
            // piano hinge's bore). Faces within ±100 keep exactly the
            // window the tuned fixtures were measured on.
            let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in brep.face_outer_loop_sample_positions(face_handle, 8) {
                let v = (p - *origin).dot(axis);
                v_lo = v_lo.min(v);
                v_hi = v_hi.max(v);
            }
            let pad = (v_hi - v_lo).max(1.0);
            return (
                (-100.0, 100.0),
                ((v_lo - pad).min(-100.0), (v_hi + pad).max(100.0)),
            );
        }
        SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => {
            // Other non-plane infinite surfaces — historical default.
            return ((-100.0, 100.0), (-100.0, 100.0));
        }
    };

    // Project each vertex onto the plane's u/v axes.
    let mut u_lo = f64::INFINITY;
    let mut u_hi = f64::NEG_INFINITY;
    let mut v_lo = f64::INFINITY;
    let mut v_hi = f64::NEG_INFINITY;

    for p in &positions {
        let d = *p - plane_origin;
        let u_val = d.dot(&u_axis);
        let v_val = d.dot(&v_axis);
        u_lo = u_lo.min(u_val);
        u_hi = u_hi.max(u_val);
        v_lo = v_lo.min(v_val);
        v_hi = v_hi.max(v_val);
    }

    // Add generous padding.
    let u_extent = (u_hi - u_lo).max(1.0);
    let v_extent = (v_hi - v_lo).max(1.0);
    u_lo -= u_extent;
    u_hi += u_extent;
    v_lo -= v_extent;
    v_hi += v_extent;

    // Override only the infinite components.
    let u_range = (
        if u_min.is_finite() { u_min } else { u_lo },
        if u_max.is_finite() { u_max } else { u_hi },
    );
    let v_range = (
        if v_min.is_finite() { v_min } else { v_lo },
        if v_max.is_finite() { v_max } else { v_hi },
    );

    (u_range, v_range)
}

/// Collect vertex positions from the outer loop of a face by walking half-edges.
///
/// Uses a bounded iteration limit to prevent infinite loops on broken topology.
fn face_vertex_positions(brep: &BRep, face_handle: FaceHandle) -> Vec<Point3> {
    let face = &brep.faces[face_handle];
    let loop_handle = face.outer_loop;
    let loop_data = match brep.loops.get(loop_handle) {
        Some(l) => l,
        None => return Vec::new(),
    };
    let start_he = loop_data.half_edge;
    if !brep.half_edges.contains_key(start_he) {
        return Vec::new();
    }

    let mut positions = Vec::new();
    let mut current = start_he;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        let he = &brep.half_edges[current];
        positions.push(brep.vertices[he.origin].position);
        current = he.next;
        if current == start_he {
            break;
        }
    }
    positions
}

#[path = "classify_ray.rs"]
mod classify_ray;
#[path = "classify_disputed.rs"]
pub(crate) mod disputed;
#[path = "classify_ray_solid.rs"]
mod ray_solid;
use classify_ray::ray_crossing_count;
pub use disputed::RayVotes;
pub(crate) use ray_solid::{RaySolid, UvWindow, point_in_solid_final_on};

/// Directions for the multi-ray voting scheme.
///
/// These are intentionally non-axis-aligned to reduce the chance of hitting
/// edges, vertices, or coincident surfaces.
const RAY_DIRECTIONS: [Vec3; 6] = [
    Vec3 {
        x: 1.0,
        y: 0.1,
        z: 0.05,
    },
    Vec3 {
        x: 0.05,
        y: 1.0,
        z: 0.1,
    },
    Vec3 {
        x: 0.1,
        y: 0.05,
        z: 1.0,
    },
    Vec3 {
        x: -0.7,
        y: 0.5,
        z: 0.3,
    },
    Vec3 {
        x: 0.3,
        y: -0.7,
        z: 0.5,
    },
    Vec3 {
        x: 0.5,
        y: 0.3,
        z: -0.7,
    },
];
/// Classify a 3D point as inside, outside, or on the boundary of a solid.
///
/// Casts several rays from `point` and counts transversal crossings with
/// the solid's faces: an odd count says inside, an even one outside. Rays
/// that agree decide. Where they disagree, or none was conclusive, the
/// question is asked of the geometry instead (`classify_disputed`): the
/// point's distance from the faces, then its winding number about them.
///
/// Undecided where that does not decide either (faces that do not close).
pub fn point_in_solid(
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
) -> Answer<PointClassification> {
    let tolerance = &popkern_core::tolerance::Tolerance::default();
    point_in_solid_impl(point, solid, face_aabbs, tolerance, false, None)
}

/// [`point_in_solid`] for FINAL bodies (boolean inputs/outputs, not
/// mid-split states): a hit landing inside a face's inner loop is a
/// genuine VOID and is skipped. Mid-split "inner loops" are covered
/// by sibling island faces, where the double-hit self-corrects by
/// parity — skipping there flips classifications (measured: a plain
/// wedge subtract classified everything Inside and returned an empty
/// body).
pub fn point_in_solid_final(
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
) -> Answer<PointClassification> {
    let tolerance = &popkern_core::tolerance::Tolerance::default();
    point_in_solid_impl(point, solid, face_aabbs, tolerance, true, None)
}

fn point_in_solid_impl(
    point: &Point3,
    solid: &BRep,
    face_aabbs: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
    skip_hole_hits: bool,
    rays: Option<&RaySolid<'_>>,
) -> Answer<PointClassification> {
    if crate::face_box::outside_closed_body(point, solid, face_aabbs, tolerance) {
        return Answer::Known(PointClassification::Outside);
    }
    let mut votes = RayVotes::default();
    let ray_trace = popkern_core::trace::trace_enabled("ray-classify");
    for direction in &RAY_DIRECTIONS {
        // An inconclusive ray is no vote.
        let count = ray_crossing_count(
            point,
            direction,
            solid,
            face_aabbs,
            tolerance,
            skip_hole_hits,
            rays,
        );
        if ray_trace {
            eprintln!(
                "  [ray] p=({:.2},{:.2},{:.2}) d=({:.2},{:.2},{:.2}) -> {count:?}",
                point.x, point.y, point.z, direction.x, direction.y, direction.z
            );
        }
        match count {
            Ok(n) if n % 2 == 1 => votes.inside += 1,
            Ok(_) => votes.outside += 1,
            Err(()) => {}
        }
        // THREE rays (was two): a solver bias that loses one root the
        // same way on every radial direction (line × helical-flank
        // misses, PK-460/464) flips parity consistently for the first
        // two similar directions, while later directions with different
        // geometry (an axial ray up a bore void crosses no flank at all)
        // vote honestly. A disagreement decides nothing, so it ends the
        // vote.
        if votes.inside.max(votes.outside) >= 3 || votes.inside.min(votes.outside) > 0 {
            break;
        }
    }
    match (votes.inside, votes.outside) {
        (1.., 0) => Answer::Known(PointClassification::Inside),
        (0, 1..) => Answer::Known(PointClassification::Outside),
        _ => disputed::settle(point, solid, face_aabbs, tolerance, votes),
    }
}

// ---------------------------------------------------------------------------
// 5. Classify all fragments
// ---------------------------------------------------------------------------

/// Pick a representative sample point on a face for classification.
///
/// Tries UV-centroid sampling first (using pcurves to find a point guaranteed
/// inside the face boundary), then falls back to edge midpoint (for faces with
/// inner loops) or vertex centroid (for simple faces). Falls back to the surface
/// parameter midpoint for faces without vertices.
pub(crate) fn pick_sample_point(brep: &BRep, face_handle: FaceHandle) -> Point3 {
    let face = &brep.faces[face_handle];

    // Try UV-centroid sampling for faces with surface geometry and pcurves.
    if let Some(pt) = uv_centroid_sample(brep, face_handle) {
        return pt;
    }

    // A whole closed surface on its own seams: the middle of its chart.
    // Its vertices are its poles, and their centroid the ball's centre,
    // off the surface (corpus SL-X3 665: a ball's void found no point
    // inside itself and was left a solid of its own).
    if let Some(on_face) = &face.surface
        && crate::clip::face_covers_full_chart(brep, face_handle)
    {
        let ((u0, u1), (v0, v1)) = on_face.geometry.parameter_range();
        let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        if u.is_finite() && v.is_finite() {
            return on_face.geometry.point_at(u, v);
        }
    }

    // For faces with inner loops, use the midpoint of an outer-loop edge.
    // The centroid can fall inside a hole, giving wrong classification.
    if !face.inner_loops.is_empty() {
        let loop_data = match brep.loops.get(face.outer_loop) {
            Some(l) => l,
            None => return Point3::new(0.0, 0.0, 0.0),
        };
        let start_he = loop_data.half_edge;
        if let Some(he) = brep.half_edges.get(start_he) {
            let origin = brep.vertices[he.origin].position;
            if let Some(next_he) = brep.half_edges.get(he.next) {
                let dest = brep.vertices[next_he.origin].position;
                return Point3::new(
                    (origin.x + dest.x) * 0.5,
                    (origin.y + dest.y) * 0.5,
                    (origin.z + dest.z) * 0.5,
                );
            }
        }
    }

    // Use vertex centroid — reliable for convex polygonal faces without holes.
    let positions = face_vertex_positions(brep, face_handle);
    if !positions.is_empty() {
        let n = positions.len() as f64;
        let sum = positions.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
            Vec3::new(acc.x + p.x, acc.y + p.y, acc.z + p.z)
        });
        return Point3::new(sum.x / n, sum.y / n, sum.z / n);
    }

    // Fall back to surface parameter midpoint.
    let face = &brep.faces[face_handle];
    if let Some(surface_on_face) = face.surface.as_ref() {
        let ((u_min, u_max), (v_min, v_max)) = face_parameter_range(brep, face_handle);
        let u_mid = (u_min + u_max) * 0.5;
        let v_mid = (v_min + v_max) * 0.5;
        return surface_on_face.geometry.point_at(u_mid, v_mid);
    }

    // Last resort — origin.
    Point3::new(0.0, 0.0, 0.0)
}

#[path = "classify_uv_sample.rs"]
mod uv_sample;
pub(crate) use uv_sample::face_grid_samples;
use uv_sample::uv_centroid_sample;

#[cfg(test)]
#[path = "classify_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "classify_edge_tests.rs"]
mod edge_tests;

#[cfg(test)]
#[path = "classify_plane_window_tests.rs"]
mod plane_window_tests;
