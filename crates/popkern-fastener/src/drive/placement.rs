//! Where a drive goes on a face: a point of it, and the way in.

use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::chart::ops::chart_normal;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::intersection::{SurfaceCurveIntersection, intersect_surface_curve};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry, closest_point_from_seeds};
use popkern_core::geometry::uv_projection::{bounded_parameter_range, project_point_to_uv};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use popkern_bool::{PointClassification, face_bounding_boxes, point_in_solid_final};

use crate::FastenerError;

/// Samples along each edge of the face's outline when finding its middle.
const OUTLINE_SAMPLES: usize = 32;
/// Starts per axis when dropping a point onto a free-form surface.
const DROP_STARTS: usize = 24;

/// The axis that drives into `face`: the point of it nearest `near`
/// (its middle when `None`), and the surface normal there turned into
/// the material.
///
/// The middle is where the line through the centroid of the area the
/// face's outer boundary spans, square to that area, meets the face: a
/// plate's centre, a dome's pole. A face that wraps round its axis, or
/// with a hole at its middle, has no such point and needs `near`.
///
/// # Errors
///
/// [`FastenerError::DrivePlacement`] when the face has no usable middle,
/// or the point found is not on the body's boundary.
pub fn drive_axis_on_face(
    body: &BRep,
    face: FaceHandle,
    near: Option<Point3>,
) -> Result<(Point3, Vec3), FastenerError> {
    let tolerance = popkern_core::tolerance::Tolerance::default();
    let fail = |detail: &str| FastenerError::DrivePlacement {
        detail: detail.to_string(),
    };
    let surface = &body
        .faces
        .get(face)
        .and_then(|f| f.surface.as_ref())
        .ok_or_else(|| fail("the face has no surface"))?
        .geometry;
    let candidates = match near {
        Some(p) => drop_onto(surface, &p).into_iter().collect(),
        None => middles(body, face, surface, tolerance),
    };
    // The material is on one side of the face and not on the other. Off
    // the face, on its surface's extension, both sides read the same.
    let step = probe_step(body, tolerance);
    let boxes = face_bounding_boxes(body);
    let inside = |p: Point3| {
        point_in_solid_final(&p, body, &boxes)
            .known()
            .map(|c| c == PointClassification::Inside)
    };
    let chart = ChartDescriptor::of(surface, &tolerance);
    for (u, v) in candidates {
        let origin = surface.point_at(u, v);
        // A ball's is its radius; another surface's the chart service's,
        // which a cap's pole has where the chart's own partials vanish.
        let normal = match surface {
            SurfaceGeometry::Sphere { center, .. } => (origin - *center).normalized(),
            _ => chart_normal(&chart, surface, (u, v), origin, tolerance.linear()),
        };
        let Some(normal) = normal else {
            continue;
        };
        match (
            inside(origin + normal * step),
            inside(origin - normal * step),
        ) {
            (Some(true), Some(false)) => return Ok((origin, normal)),
            (Some(false), Some(true)) => return Ok((origin, normal * -1.0)),
            _ => {}
        }
    }
    Err(fail(match near {
        Some(_) => "the point of the surface nearest the one given is not on the face",
        None => {
            "the face has no middle to drive into (it wraps round, or has a hole there): \
             give a point on it"
        }
    }))
}

/// The surface parameters nearest `p`, however far off it lies.
fn drop_onto(surface: &SurfaceGeometry, p: &Point3) -> Option<(f64, f64)> {
    let SurfaceGeometry::Nurbs(nurbs) = surface else {
        return project_point_to_uv(surface, p);
    };
    let ((u0, u1), (v0, v1)) = nurbs.parameter_range();
    let at = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 + 0.5) / DROP_STARTS as f64;
    let starts: Vec<(f64, f64)> = (0..DROP_STARTS * DROP_STARTS)
        .map(|k| (at(u0, u1, k / DROP_STARTS), at(v0, v1, k % DROP_STARTS)))
        .collect();
    closest_point_from_seeds(nurbs, p, &starts, (false, false), 6)
}

/// Where the line square to the face's outline through its centroid
/// meets the face's surface, nearest the centroid first.
fn middles(
    body: &BRep,
    face: FaceHandle,
    surface: &SurfaceGeometry,
    tolerance: Tolerance,
) -> Vec<(f64, f64)> {
    let Some((centroid, normal, extent)) = outline_area(body, face) else {
        return Vec::new();
    };
    let line = CurveGeometry::Line {
        origin: centroid,
        direction: normal,
    };
    let positions = body.face_outer_loop_sample_positions(face, OUTLINE_SAMPLES);
    let (u_range, v_range) = match surface {
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Cone { .. } => bounded_parameter_range(&positions, surface),
        _ => surface.parameter_range(),
    };
    // A face's bulge over its outline is within its own extent.
    let reach = (-2.0 * extent, 2.0 * extent);
    let Ok(found) = intersect_surface_curve(surface, u_range, v_range, &line, reach, &tolerance)
    else {
        return Vec::new();
    };
    let mut hits: Vec<(f64, (f64, f64))> = found
        .intersections
        .iter()
        .filter_map(|hit| match hit {
            SurfaceCurveIntersection::Point { t, u, v, .. } => Some((t.abs(), (*u, *v))),
            SurfaceCurveIntersection::Overlap { .. } => None,
        })
        .collect();
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    hits.into_iter().map(|(_, uv)| uv).collect()
}

/// How far off the surface the sides are read: well past the tolerance,
/// well under any wall.
fn probe_step(body: &BRep, tolerance: Tolerance) -> f64 {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for (_, v) in body.vertices.iter() {
        let p = [v.position.x, v.position.y, v.position.z];
        for i in 0..3 {
            low[i] = low[i].min(p[i]);
            high[i] = high[i].max(p[i]);
        }
    }
    let size = (0..3).map(|i| high[i] - low[i]).fold(0.0, f64::max);
    (1e-4 * size).max(20.0 * tolerance.linear())
}

/// The area a face's outer boundary spans: its centroid, unit normal and
/// the boundary's extent. `None` when the area vanishes (a cylinder's
/// wall, a whole ball).
fn outline_area(body: &BRep, face: FaceHandle) -> Option<(Point3, Vec3, f64)> {
    let mut ring = body.face_outer_loop_sample_positions(face, OUTLINE_SAMPLES);
    let first = *ring.first()?;
    ring.push(first);
    let fan = || {
        ring.windows(2)
            .map(move |w| (w[0], w[1], (w[0] - first).cross(&(w[1] - first))))
    };
    let area = fan().fold(Vec3::new(0.0, 0.0, 0.0), |sum, (_, _, a)| sum + a);
    let extent = ring
        .iter()
        .map(|p| p.distance_to(&first))
        .fold(0.0, f64::max);
    let normal = area.normalized()?;
    let total = area.dot(&normal);
    if total <= 1e-3 * extent * extent {
        return None;
    }
    let offset = fan().fold(Vec3::new(0.0, 0.0, 0.0), |sum, (p, q, a)| {
        sum + ((p - first) + (q - first)) * (a.dot(&normal) / (3.0 * total))
    });
    Some((first + offset, normal, extent))
}
