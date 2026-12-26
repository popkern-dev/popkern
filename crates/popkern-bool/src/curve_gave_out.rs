//! Curves that stop inside a face for want of a way on.
//!
//! A followed curve says how each end stopped
//! ([`CurveEnd`](popkern_core::geometry::curve_account::CurveEnd)). Where the
//! solver gave out, the piece it returned is good as far as it goes; it is
//! the whole intersection only if it had nowhere left to go: its end lies on
//! the boundary of one of its faces, or on another curve of the same bodies.
//! An end inside both faces and on nothing is asked of the contact classifier:
//! where the surfaces are one place about it the trace ran inside an area
//! both faces cover, where every point solves the equations and no direction
//! is better than another. A piece loose at both ends in such an area is no
//! curve and goes; the area's own edges are its curves. Any other loose end
//! is a curve cut short, and the boolean declines by name.

use popkern_core::decision::emit;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_account::CurveStop;
use popkern_core::geometry::intersection::contact_classify::{ContactScale, classify_contact};
use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::geometry::uv_projection::project_point_to_uv;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::decision::BoolDecision;
use crate::error::{BoolDiagnostics, BoolError, EntityRef, Stage};
use crate::intersect::IntersectionRecord;

/// Two ends within this many tolerances are one place, as the solver takes
/// two traces passing within it for one curve.
const ONE_PLACE: f64 = 10.0;

/// The ends of `records` the solver gave out at, inside both faces and on no
/// other record: the record's index, why, and where.
fn loose_stops(
    records: &[IntersectionRecord],
    (a, b): (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Vec<(usize, CurveStop, Point3)> {
    let reach = ONE_PLACE * tolerance.linear();
    let on_other = |i: usize, p: &Point3| {
        records.iter().enumerate().any(|(j, r)| {
            let c = &r.curve.curve_3d;
            let foot = || crate::curve_projection::project_onto_curve_dense(c, p);
            j != i && foot().is_some_and(|t| c.point_at(t).distance_to(p) <= reach)
        })
    };
    let mut loose = Vec::new();
    for (i, r) in records.iter().enumerate() {
        let (t0, t1) = r.curve.curve_3d.parameter_range();
        for (why, t) in r.curve.account.stops().into_iter().zip([t0, t1]) {
            let Some(why) = why else { continue };
            let p = r.curve.curve_3d.point_at(t);
            let held = a.point_near_face_boundary(r.face_a, &p, reach)
                || b.point_near_face_boundary(r.face_b, &p, reach)
                || on_other(i, &p);
            if !held {
                loose.push((i, why, p));
            }
        }
    }
    loose
}

/// Whether the surfaces of `r` are one place about its curve's point at `t`:
/// there they are parallel, a tilt under the tolerance over the smaller
/// face, and the contact classifier finds no gap opening round it. The point
/// is the first surface's, its foot on the second read afresh (a trace with
/// no direction to follow has pcurves a hundred tolerances apart).
fn one_place(
    r: &IntersectionRecord,
    t: f64,
    (a, b): (&BRep, &BRep),
    tolerance: &Tolerance,
) -> bool {
    let read = || {
        let sa = &a.faces.get(r.face_a)?.surface.as_ref()?.geometry;
        let sb = &b.faces.get(r.face_b)?.surface.as_ref()?.geometry;
        let size = |body: &BRep, face| {
            body.face_extent_box(face)
                .map(|e| e.min.distance_to(&e.max))
        };
        let extent = size(a, r.face_a)?.min(size(b, r.face_b)?);
        let uv = r.curve.curve_uv1.point_at(t);
        let p = sa.point_at(uv.x, uv.y);
        let foot = project_point_to_uv(sb, &p)?;
        let (na, nb) = (sa.normal_at(uv.x, uv.y), sb.normal_at(foot.0, foot.1));
        let apart = sb.point_at(foot.0, foot.1).distance_to(&p);
        let tilt = na.cross(&nb).length() * extent;
        if !tolerance.within_linear(apart) || !tolerance.within_linear(tilt) {
            return Some(false);
        }
        let scale = ContactScale {
            linear: tolerance.linear(),
            extent,
        };
        let read = classify_contact(sa, (uv.x, uv.y), sb, foot, scale).ok()?;
        Some(read.kind.is_coincident())
    };
    // Unread, the end stays unexplained and the curve declines.
    read() == Some(true)
}

/// Settle the loose ends of `records`: a piece traced inside an area both its
/// faces cover goes (a `TraceInSharedArea` record), one that runs from
/// elsewhere into such an area stays, and any other is a curve cut short,
/// the intersection stage's decline.
pub(crate) fn settle_loose_stops(
    records: &mut Vec<IntersectionRecord>,
    bodies: (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Result<(), BoolDiagnostics> {
    let loose = loose_stops(records, bodies, tolerance);
    let mut no_curve = Vec::new();
    for &(i, why, at) in &loose {
        let r = &records[i];
        let faces = (r.face_a, r.face_b);
        let (t0, t1) = r.curve.curve_3d.parameter_range();
        let shared = |t: f64| one_place(r, t, bodies, tolerance);
        let end = [t0, t1]
            .into_iter()
            .find(|&t| r.curve.curve_3d.point_at(t) == at);
        if !end.is_some_and(shared) {
            emit(BoolDecision::CurveGaveOut { faces, why, at });
            return Err(cut_short(records, faces, why, at));
        }
        let both = loose.iter().filter(|(j, ..)| *j == i).count() == 2;
        if both && !no_curve.contains(&i) && [t0, 0.5 * (t0 + t1), t1].into_iter().all(shared) {
            emit(BoolDecision::TraceInSharedArea { faces, at });
            no_curve.push(i);
        }
    }
    let mut index = 0;
    records.retain(|_| {
        index += 1;
        !no_curve.contains(&(index - 1))
    });
    Ok(())
}

/// The decline of a curve cut short.
fn cut_short(
    records: &[IntersectionRecord],
    faces: (FaceHandle, FaceHandle),
    why: CurveStop,
    at: Point3,
) -> BoolDiagnostics {
    let error = BoolError::CurveGaveOut { faces, why, at };
    let mut diagnostics = BoolDiagnostics {
        failed_stage: Some(Stage::Intersection),
        intersection_curves: records.iter().map(|r| r.curve.clone()).collect(),
        ..BoolDiagnostics::default()
    };
    diagnostics.add(crate::error::DiagnosticEntry {
        severity: crate::error::Severity::Error,
        phase: Stage::Intersection,
        message: error.to_string(),
        entities: vec![EntityRef::FacePair(faces.0, faces.1)],
        location: Some(at),
        measured_value: None,
        remediation: Some(error.remediation_hint()),
    });
    diagnostics.error = Some(error);
    diagnostics
}

#[cfg(test)]
#[path = "curve_gave_out_tests.rs"]
mod tests;
