//! Torus strips ending on a MERIDIAN end plane (PK-769): an arc rim
//! filleted alone, its strip an analytic torus, running out square on a
//! flat face that contains the torus axis (the D profile's flat side).
//! There the terminal section is the exact minor circle, centred on the
//! spine circle at that station, in the plane normal to the spine
//! tangent. Locally that is the section of the cylinder with that
//! centre, axis (the spine tangent) and radius (the minor radius), so
//! the cylinder terminal-arc repair settles it, and the strip's pcurve is
//! then stated in the torus's own chart ([`image_on_strip`]).
//!
//! Any other end plane cuts the torus in a quartic, not a circle: that
//! end declines as `NonCylinderStrip` (fixture-less; the stale stubs
//! stay and the pipeline's curve-surface gate reports them).

use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::uv_projection::project_point_to_uv;
use popkern_core::geometry::{Point3, SurfaceEval, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use super::terminal_arc_trim::{CornerCandidate, StripCylinder};
use crate::types::TerminalArcTrimDeclineReason;

/// Distance from `p` to the torus `(center, unit axis, major, minor)`.
pub(super) fn torus_distance(
    p: &Point3,
    center: &Point3,
    axis: &Vec3,
    major: f64,
    minor: f64,
) -> f64 {
    let w = *p - *center;
    let axial = w.dot(axis);
    let radial = (w - *axis * axial).length();
    (((radial - major).powi(2) + axial * axial).sqrt() - minor).abs()
}

/// The local section cylinder of the torus strip `c.strip_face` at its
/// stale corner, when the strip's end plane (the stubs' common cap)
/// contains the torus axis.
///
/// # Errors
///
/// `NonCylinderStrip` when the end plane is not a meridian plane (or
/// the strip is not a torus); `NoCommonPlanarCap` when the stubs do not
/// bound one planar face.
pub(super) fn meridian_section_cylinder(
    brep: &BRep,
    c: &CornerCandidate,
    tolerance: &Tolerance,
) -> Result<StripCylinder, TerminalArcTrimDeclineReason> {
    let geometry = |face: FaceHandle| {
        brep.faces
            .get(face)
            .and_then(|f| f.surface.as_ref())
            .map(|s| s.geometry.clone())
    };
    let Some(SurfaceGeometry::Torus {
        center,
        axis,
        major_radius,
        minor_radius,
    }) = geometry(c.strip_face)
    else {
        return Err(TerminalArcTrimDeclineReason::NonCylinderStrip);
    };
    let twin_face = |he: HalfEdgeHandle| -> Option<FaceHandle> {
        let tw = brep.half_edges.get(brep.half_edges.get(he)?.mate()?)?;
        Some(brep.loops.get(tw.loop_)?.face)
    };
    let cap = twin_face(c.he_in)
        .filter(|f| twin_face(c.he_out) == Some(*f))
        .ok_or(TerminalArcTrimDeclineReason::NoCommonPlanarCap)?;
    let Some(SurfaceGeometry::Plane { origin, normal, .. }) = geometry(cap) else {
        return Err(TerminalArcTrimDeclineReason::NoCommonPlanarCap);
    };
    let (Some(a), Some(n)) = (axis.normalized(), normal.normalized()) else {
        return Err(TerminalArcTrimDeclineReason::NonCylinderStrip);
    };
    // Meridian: the plane holds the axis (its normal ⟂ the axis, the
    // torus centre on it).
    let meridian = n.dot(&a).abs() <= 1e-9 && (center - origin).dot(&n).abs() <= tolerance.linear();
    if !meridian {
        return Err(TerminalArcTrimDeclineReason::NonCylinderStrip);
    }
    // The spine point in this plane on the corner's side of the axis.
    let corner = brep
        .vertices
        .get(c.corner)
        .map(|v| v.position)
        .ok_or(TerminalArcTrimDeclineReason::NonCylinderStrip)?;
    let w = corner - center;
    let radial = (w - a * w.dot(&a))
        .normalized()
        .ok_or(TerminalArcTrimDeclineReason::NonCylinderStrip)?;
    Ok(StripCylinder {
        origin: center + radial * major_radius,
        axis: n,
        radius: minor_radius,
    })
}

/// `image`, a section arc's pcurve in the chart of its local cylinder
/// `cyl`, in the chart of the face it bounds: itself on a cylinder, the
/// meridian `u = const` on a torus. The two charts are not each other's:
/// a torus face kept the cylinder's image as its face-use trim, and its
/// area read half of itself.
///
/// # Errors
///
/// `ArcBranchUnresolved` where the meridian is not the arc.
pub(super) fn image_on_strip(
    brep: &BRep,
    strip_face: FaceHandle,
    cyl: &StripCylinder,
    image: &Pcurve,
    tolerance: &Tolerance,
) -> Result<Pcurve, TerminalArcTrimDeclineReason> {
    let unresolved = TerminalArcTrimDeclineReason::ArcBranchUnresolved;
    let Some(torus @ SurfaceGeometry::Torus { .. }) = brep
        .faces
        .get(strip_face)
        .and_then(|f| f.surface.as_ref())
        .map(|s| &s.geometry)
    else {
        return Ok(image.clone());
    };
    let local = SurfaceGeometry::Cylinder {
        origin: cyl.origin,
        axis: cyl.axis,
        radius: cyl.radius,
    };
    let (t0, t1) = image.parameter_range();
    let place = |f: f64| {
        let q = image.point_at(t0 + (t1 - t0) * f);
        local.point_at(q.x, q.y)
    };
    let chart = |p: Point3| project_point_to_uv(torus, &p).ok_or(unresolved);
    let (u, v0) = chart(place(0.0))?;
    // The arc is a minor one: its end is on the branch nearest its start.
    let v1 = super::terminal_arc_oblique::unwrap_near(chart(place(1.0))?.1, v0);
    let pos_tol = tolerance.linear() * 10.0;
    for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
        if torus.point_at(u, v0 + (v1 - v0) * f).distance_to(&place(f)) > pos_tol {
            return Err(unresolved);
        }
    }
    Ok(Pcurve::linear((u, v0), (u, v1), 0.0, 1.0))
}
