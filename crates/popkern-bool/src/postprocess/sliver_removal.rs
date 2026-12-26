//! Sliver face removal via Euler operators.
//!
//! Implements the §8.3.1 acceptance criterion: "no sliver face (area
//! < tolerance² or aspect ratio > configurable threshold) in output."
//!
//! The detection side already exists in `imprint::sliver`. This module
//! adds the cleanup side: finds the slivers, then merges each one
//! into a non-sliver neighbor via [`BRep::kef`] (kill edge, kill
//! face). Validation runs after every removal; if a removal would
//! corrupt topology the pass stops immediately rather than making
//! things worse.
//!
//! Same conservative pattern as `remove_redundant_edges_safe` in
//! `operation.rs` — single-step removals with rollback on validation
//! failure.

use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::uv_projection::project_point_to_uv;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use crate::clip::face_vertex_positions;
use crate::imprint::sliver::{SliverThresholds, analyze_face_polygon};

/// Report from a sliver removal pass.
#[derive(Debug, Clone, Default)]
pub struct SliverRemovalReport {
    /// Number of sliver faces detected at the start of the pass.
    pub detected: usize,
    /// Number of slivers successfully removed via KEF.
    pub removed: usize,
    /// Number of slivers that could not be removed safely (no
    /// non-sliver neighbor, KEF preconditions failed, or post-KEF
    /// validation failed).
    pub failed: usize,
    /// Set when the pass aborted early because validation failed
    /// after a KEF; the message describes the failure.
    pub aborted_with: Option<String>,
}

impl SliverRemovalReport {
    /// Returns true if every detected sliver was removed.
    pub fn fully_cleaned(&self) -> bool {
        self.removed == self.detected && self.aborted_with.is_none()
    }
}

/// Remove sliver faces from a BRep, merging each into a non-sliver
/// neighbor via [`BRep::kef`].
///
/// Validation runs after every individual KEF. If a removal corrupts
/// the topology, the pass stops immediately and records the failure
/// in [`SliverRemovalReport::aborted_with`]; remaining slivers are
/// left in place.
///
/// # Arguments
///
/// * `brep` — the BRep to clean (mutated in place).
/// * `tolerance` — the boolean tolerance the result was produced
///   under. Sliver thresholds are derived from this via
///   [`SliverThresholds::from_tolerance`].
pub fn remove_slivers(brep: &mut BRep, tolerance: &Tolerance) -> SliverRemovalReport {
    remove_slivers_in(brep, tolerance, &crate::serve_region::ServeRegion::Whole)
}

/// [`remove_slivers`] for the slivers `region` admits, absorbed only
/// into neighbours it admits (a merge kills a face and creates none,
/// so the region stays exact).
pub(crate) fn remove_slivers_in(
    brep: &mut BRep,
    tolerance: &Tolerance,
    region: &crate::serve_region::ServeRegion,
) -> SliverRemovalReport {
    let thresholds = SliverThresholds::from_tolerance(tolerance.linear() * 5.0);
    // A sliver may only be ABSORBED into a face whose surface
    // geometrically contains it — KEF rewires topology without
    // moving geometry, so absorbing into a non-coincident neighbor
    // deletes real material while the fast validation stays green
    // (measured: a 600x4 slab-cut end face — thin by aspect ratio,
    // 2400 in area — was merged into a face 600 away; the served
    // "solid" carried 3 watertightness gaps and edge curves 6.0e2
    // off their wired faces, the same silent-deletion family as the
    // PK-150 cylinder wall). "Contains" is the tolerance band itself:
    // a band of 50 tolerances absorbed a wedge's end faces, real
    // material 5e-5 thick at linear 1e-6, into the top face, and the
    // served edges sat 10 off their faces (PK-1137).
    let absorb_distance = tolerance.linear();

    // Snapshot detected slivers up front. Detection during the pass
    // would race with the topology mutations.
    let slivers: Vec<FaceHandle> = brep
        .faces
        .keys()
        .filter(|fh| {
            if !region.admits_face(*fh) {
                return false;
            }
            // The vertex-polygon area/aspect proxy is only faithful
            // for faces whose boundary is a simple 3-D polygon. A
            // wrap-around face (periodic wall carrying seam edges or
            // closed rim edges) encloses near-zero Newell area no
            // matter its true extent — measured: the cylinder wall
            // of a prism∪cylinder union was "detected" as a sliver
            // and KEF-merged away, silently deleting the wall while
            // the body still validated. Skip such faces entirely.
            if face_boundary_wraps(brep, *fh) {
                return false;
            }
            let positions = face_vertex_positions(brep, *fh);
            if positions.len() >= 3 && !analyze_face_polygon(&positions, &thresholds).is_sliver {
                return false;
            }
            // A face whose VERTEX polygon is degenerate is not
            // necessarily a sliver: a bigon bounded by two CURVED
            // edges (a torus bulge between its rim arc and a cutter's
            // spiric) encloses macroscopic area the vertex polygon
            // cannot see (PK-295, measured: three 0.87 × 0.10 bulge
            // faces of a rim-filleted cylinder subtraction were
            // "slivers" by vertex count and KEF-eaten; the served body
            // carried three edges 1.0e-1 off their wired faces and 150
            // open mesh edges), nor can it see a strip whose vertices
            // all lie on one line while an arc bounds its other side
            // (a rod's cap strip 0.008 wide between a chord and its rim
            // arc, its four vertices on the chord, was absorbed into a
            // cap facing the other way and left its hole wound
            // backwards, three crossing rods). Rebuild the polygon from
            // sampled edge curves and judge THAT; only a curve-sampled
            // polygon that is itself degenerate is a sliver.
            let sampled = sampled_boundary_polygon(brep, *fh);
            if sampled.len() < 3 {
                return true;
            }
            analyze_face_polygon(&sampled, &thresholds).is_sliver
        })
        .collect();

    let mut report = SliverRemovalReport {
        detected: slivers.len(),
        ..SliverRemovalReport::default()
    };

    for sliver in slivers {
        // The face may have already been removed by an earlier KEF
        // (kef merges TWO faces — its twin in the surviving face's
        // loop disappears too).
        if !brep.faces.contains_key(sliver) {
            report.removed += 1;
            continue;
        }

        // Find a half-edge in a non-sliver neighbor that we can pass
        // to kef. kef survives `half_edge.loop_.face` and kills the
        // twin's face — so we want to choose `chosen` such that the
        // sliver is reachable through its twin.
        let chosen = find_killing_half_edge(brep, sliver, &thresholds, absorb_distance, region);
        let Some(he) = chosen else {
            // No safe neighbor exists (sliver fully surrounded by
            // other slivers, or only neighbor is itself).
            report.failed += 1;
            continue;
        };

        match brep.kef(he) {
            Ok(_) => {
                // Validate the topology after the removal. If the
                // KEF corrupted the structure, stop the pass — better
                // to leave slivers behind than to compound the damage.
                if let Err(e) = brep.validate() {
                    report.aborted_with = Some(format!("validate after KEF: {e}"));
                    report.failed += 1;
                    break;
                }
                report.removed += 1;
            }
            Err(_) => {
                // KEF preconditions failed (e.g. half-edge and twin
                // in the same loop — bridge edge that would create
                // a non-manifold). Skip this sliver and continue.
                report.failed += 1;
            }
        }
    }

    report
}

/// Find a half-edge that, when passed to `kef`, would survive a
/// non-sliver neighbor and kill the sliver `target` face.
///
/// Returns `None` if every neighbor of `target` is itself a sliver
/// or if `target` has no shared edges (degenerate case).
fn find_killing_half_edge(
    brep: &BRep,
    target: FaceHandle,
    thresholds: &SliverThresholds,
    absorb_distance: f64,
    region: &crate::serve_region::ServeRegion,
) -> Option<HalfEdgeHandle> {
    let face_data = brep.faces.get(target)?;
    let outer_loop = face_data.outer_loop;
    let loop_data = brep.loops.get(outer_loop)?;
    let start = loop_data.half_edge;

    let mut cursor = start;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        let he = brep.half_edges.get(cursor)?;
        let twin = he.mate().and_then(|m| brep.half_edges.get(m))?;
        let twin_loop = brep.loops.get(twin.loop_)?;
        let neighbor_face = twin_loop.face;

        // Skip the seam case where both half-edges are in the same
        // face — kef would fail its precondition.
        if neighbor_face != target && region.admits_face(neighbor_face) {
            // Check whether the neighbor is itself a sliver. If it
            // is, skip — merging two slivers doesn't help.
            let neighbor_positions = face_vertex_positions(brep, neighbor_face);
            let neighbor_is_sliver = if neighbor_positions.len() >= 3 {
                analyze_face_polygon(&neighbor_positions, thresholds).is_sliver
            } else {
                true
            };
            if !neighbor_is_sliver
                && sliver_lies_on_face_surface(brep, target, neighbor_face, absorb_distance)
            {
                // Pass the TWIN to kef: kef will survive the twin's
                // face (the neighbor) and kill `cursor`'s face (the
                // sliver `target`).
                return he.mate();
            }
        }

        cursor = he.next;
        if cursor == start {
            break;
        }
    }
    None
}

/// True when a face's outer loop carries a seam half-edge (same face
/// on both sides) or a closed edge (rim circle: origin == twin
/// origin) — the wrap-around classes whose vertex polygon is not an
/// area proxy.
fn face_boundary_wraps(brep: &BRep, face: FaceHandle) -> bool {
    let Some(f) = brep.faces.get(face) else {
        return false;
    };
    let Some(l) = brep.loops.get(f.outer_loop) else {
        return false;
    };
    let start = l.half_edge;
    let mut he = start;
    for _ in 0..brep.half_edges.len() {
        let Some(d) = brep.half_edges.get(he) else {
            return false;
        };
        let Some(tw) = d.mate().and_then(|m| brep.half_edges.get(m)) else {
            return false;
        };
        let twin_face = brep.loops.get(tw.loop_).map(|tl| tl.face);
        if twin_face == Some(face) || tw.origin == d.origin {
            return true;
        }
        he = d.next;
        if he == start {
            return false;
        }
    }
    false
}

/// True when every boundary vertex AND sampled edge-curve station of
/// `sliver`, and every point read inside it, lies on `absorber`'s surface
/// within `distance`. Faces without surface geometry accept
/// (topology-only models keep the historical behavior).
///
/// The boundary alone does not hold the face: a rod's or a cone's cap has
/// its whole rim on the wall. One with a rim piece 3.4e-7 long, a sliver by
/// that edge, was absorbed into its cone, the body left open where it stood
/// and still valid (corpus FBF-X3 16598). A face with no point to read
/// inside is held where its boundary closes on itself: no wider, on the
/// whole, than `distance`.
///
/// Vertices alone are blind to curved edges: a boss wall strip 0.16
/// wide standing 1e-4 proud of a web's top face has its four corners
/// ON the web plane while its end arcs bulge 1e-4 off it. It was
/// absorbed after the serve gate, and the served body carried two edges
/// 100x linear off their wired face (PK-780).
fn sliver_lies_on_face_surface(
    brep: &BRep,
    sliver: FaceHandle,
    absorber: FaceHandle,
    distance: f64,
) -> bool {
    let Some(surface) = brep
        .faces
        .get(absorber)
        .and_then(|f| f.surface.as_ref())
        .map(|s| &s.geometry)
    else {
        return true;
    };
    let mut worst = 0.0_f64;
    let mut probes = face_vertex_positions(brep, sliver);
    let boundary = sampled_boundary_polygon(brep, sliver);
    let inside =
        crate::operation::relation_probes::face_interior_points(brep, sliver, INSIDE_PROBES);
    if inside.is_empty() && !closes_on_itself(&boundary, distance) {
        return false;
    }
    probes.extend(boundary);
    probes.extend(inside);
    let contained = probes.iter().all(|p| {
        // A construction projection that gives up (a NURBS one whose
        // starts all end a unit off) proves nothing: the validation
        // projection measures again, and a point neither places is not
        // shown on the face, so the sliver stays (read as contained, a
        // plane face's strip 0.73 wide was absorbed into a NURBS dome a
        // thousand across, its record keeping the plane's chart, 1440).
        let uv = project_point_to_uv(surface, p).or_else(|| {
            popkern_core::geometry::uv_projection::project_point_to_uv_multisheet(surface, p)
        });
        match uv {
            Some((u, v)) => {
                let d = p.distance_to(&surface.point_at(u, v));
                worst = worst.max(d);
                d <= distance
            }
            None => {
                worst = f64::INFINITY;
                false
            }
        }
    });
    if !contained && popkern_core::trace::trace_enabled("boolean") {
        eprintln!(
            "  [sliver] absorption of {sliver:?} into {absorber:?} declined: worst vertex              distance {worst:.3e} > {distance:.3e}"
        );
    }
    contained
}

/// How many points inside a sliver are read against its absorber.
const INSIDE_PROBES: usize = 5;

/// Whether `boundary` encloses no more than a strip `width` wide along half
/// its length would.
fn closes_on_itself(boundary: &[popkern_core::geometry::Point3], width: f64) -> bool {
    let around = boundary.iter().zip(boundary.iter().cycle().skip(1));
    let length: f64 = around.map(|(p, q)| p.distance_to(q)).sum();
    let twice_area = boundary.first().map_or(0.0, |&o| {
        let fan = boundary.windows(2);
        fan.map(|w| (w[0] - o).cross(&(w[1] - o)))
            .fold(popkern_core::geometry::Vec3::new(0.0, 0.0, 0.0), |a, b| {
                a + b
            })
            .length()
    });
    twice_area <= width * length
}

/// Boundary polygon of a face sampled from its EDGE CURVES (9
/// stations per half-edge, oriented along the walk), for faces whose
/// vertex polygon is degenerate (fewer than 3 vertices, or a sliver by
/// its vertices alone). Curveless edges
/// contribute their chord endpoints.
fn sampled_boundary_polygon(brep: &BRep, face: FaceHandle) -> Vec<popkern_core::geometry::Point3> {
    use popkern_core::geometry::curve::CurveEval;
    let Some(fd) = brep.faces.get(face) else {
        return Vec::new();
    };
    let Some(ld) = brep.loops.get(fd.outer_loop) else {
        return Vec::new();
    };
    let start = ld.half_edge;
    if !brep.half_edges.contains_key(start) {
        return Vec::new();
    }
    let mut poly = Vec::new();
    let mut he = start;
    let limit = brep.half_edges.len() + 1;
    for _ in 0..limit {
        let hd = &brep.half_edges[he];
        let origin = brep.vertices[hd.origin].position;
        if let Some(curve) = brep.edges.get(hd.edge).and_then(|e| e.curve.as_ref()) {
            let eval: &dyn CurveEval = &curve.geometry;
            // Orient the samples along THIS half-edge: the stored
            // curve runs the edge's canonical direction, which is
            // the twin's direction half the time.
            let forward = eval.point_at(curve.t_start).distance_to(&origin)
                <= eval.point_at(curve.t_end).distance_to(&origin);
            for i in 0..9 {
                let f = i as f64 / 9.0;
                let f = if forward { f } else { 1.0 - f };
                poly.push(eval.point_at(curve.t_start + (curve.t_end - curve.t_start) * f));
            }
        } else {
            poly.push(origin);
        }
        he = hd.next;
        if he == start {
            break;
        }
    }
    poly
}

#[cfg(test)]
#[path = "sliver_removal_tests.rs"]
mod tests;
