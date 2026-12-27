//! Clip gaps versus marching slop between two pieces of one face
//! pair's intersection curve (PK-680).
//!
//! Consolidation welds the facing ends of a face pair's pieces when
//! they lie within the marching slop class (3.5e-4..1.2e-3 measured).
//! Pieces of one curve also end facing each other where the CLIP cut
//! the curve at two distinct junctions — and on fine features those
//! junctions can sit inside the slop class too (measured: an M2.5
//! rod's slot, whose top edge passes 2.0e-3 under the point where the
//! crest helix crosses the slot wall; the two pieces of the major
//! cylinder × wall line were averaged onto the midpoint, the crest
//! edge was split there, and its end left the flank by 8.7e-4). The
//! distance cannot tell the two apart; the trims can: between two
//! traces of one junction the curve stays inside both faces, while a
//! clip gap is exactly where it leaves one of them.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::{IntersectionRecord, endpoint_of};

/// True when the stretch of the intersection curve between the
/// facing ends of `ra` (`a_end`: its end, else its start) and `rb`
/// leaves the trim of either face: the ends are two clip junctions,
/// not two traces of one, and must keep their own positions.
pub(super) fn gap_leaves_a_face(
    a: &BRep,
    b: &BRep,
    ra: &IntersectionRecord,
    a_end: bool,
    rb: &IntersectionRecord,
    b_end: bool,
    tolerance: &Tolerance,
) -> bool {
    let outside = |brep: &BRep, face: FaceHandle, ca: &NurbsCurve, cb: &NurbsCurve| {
        let Some(mid) = chart_midpoint(brep, face, ca, a_end, cb, b_end) else {
            return false;
        };
        !crate::split_inner_loop::point_inside_face_region_uv_with_density(
            brep, face, mid, tolerance, 64,
        )
    };
    outside(a, ra.face_a, &ra.curve.curve_uv1, &rb.curve.curve_uv1)
        || outside(b, ra.face_b, &ra.curve.curve_uv2, &rb.curve.curve_uv2)
}

/// The chart midpoint of two pieces' facing ends on `face`, with the
/// second end brought onto the first's period branch. `None` when the
/// face has no surface.
fn chart_midpoint(
    brep: &BRep,
    face: FaceHandle,
    ca: &NurbsCurve,
    a_end: bool,
    cb: &NurbsCurve,
    b_end: bool,
) -> Option<Point3> {
    let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
    let end_of = |c: &NurbsCurve, end: bool| {
        let (t0, t1) = c.parameter_range();
        c.point_at(if end { t1 } else { t0 })
    };
    let (pa, mut pb) = (end_of(ca, a_end), end_of(cb, b_end));
    let (u_period, v_period) =
        popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
    if let Some(p) = u_period {
        pb.x -= p * ((pb.x - pa.x) / p).round();
    }
    if let Some(p) = v_period {
        pb.y -= p * ((pb.y - pa.y) / p).round();
    }
    Some(Point3::new(0.5 * (pa.x + pb.x), 0.5 * (pa.y + pb.y), 0.0))
}

/// True when `weld` lies off either face pair surface by more than the
/// linear tolerance (or than the ends it replaces already did): moving
/// the facing ends there would leave the records off their own
/// intersection (PK-788). Two traces of one junction weld onto their
/// midpoint within the curve's sagitta of both surfaces; two DISTINCT
/// exact junctions inside the slop gate do not — the cap of a boss
/// 1e-5 inside a ring's extreme meets the ring wall in two exact lines
/// 0.068 apart, and their averaged start sat 1e-5 off the ring wall
/// at a point no junction occupies.
pub(super) fn weld_leaves_a_surface(
    a: &BRep,
    b: &BRep,
    record: &IntersectionRecord,
    ends: [Point3; 2],
    weld: Point3,
    tolerance: &Tolerance,
) -> bool {
    let off = |brep: &BRep, face: FaceHandle, p: &Point3| -> Option<f64> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let (u, v) = surface.closest_point(p)?;
        Some(surface.point_at(u, v).distance_to(p))
    };
    [(a, record.face_a), (b, record.face_b)]
        .into_iter()
        .any(|(brep, face)| {
            let Some(d) = off(brep, face, &weld) else {
                return false;
            };
            // The solvers' own tangency band: a lens exactly one
            // tolerance deep has a sagitta of exactly one tolerance, so
            // its welded midpoint and its secant crossings must be read
            // against the same open bound.
            let scale = [ends[0], ends[1], weld]
                .iter()
                .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
                .fold(0.0, f64::max);
            let allowed = ends
                .iter()
                .filter_map(|p| off(brep, face, p))
                .fold(tolerance.tangency_band(scale), f64::max);
            d >= allowed
        })
}

/// True when one of `others` runs across the closure gap of `record`:
/// one of its ends at the record's end and the other at its start,
/// within `band`. The gap is then a stretch of the curve that record
/// holds, not marching slop, and closing it would trace that stretch
/// twice (PK-1055: a rod around a sphere's pole meets it in a loop
/// the clip cuts where it crosses each surface's seam, 0.05 apart;
/// the long arc's 0.05 "closure gap" sat under its slop gate, the
/// weld closed it at the midpoint, off both surfaces, and the short
/// arc between the seams was covered twice).
pub(super) fn gap_bridged<'r>(
    record: &IntersectionRecord,
    mut others: impl Iterator<Item = &'r IntersectionRecord>,
    band: f64,
) -> bool {
    let (s, e) = (endpoint_of(record, false), endpoint_of(record, true));
    others.any(|o| {
        let (os, oe) = (endpoint_of(o, false), endpoint_of(o, true));
        (os.distance_to(&e) <= band && oe.distance_to(&s) <= band)
            || (os.distance_to(&s) <= band && oe.distance_to(&e) <= band)
    })
}

/// Whether one of `others` ends at `p`.
pub(super) fn meets_an_end<'r>(
    p: &Point3,
    mut others: impl Iterator<Item = &'r IntersectionRecord>,
    tolerance: &Tolerance,
) -> bool {
    others.any(|o| {
        [false, true]
            .into_iter()
            .any(|end| tolerance.within_linear(endpoint_of(o, end).distance_to(p)))
    })
}

/// Where two ends a little way apart become one, each given with whether it
/// already meets another record's end. An end that does stays: moving it
/// would open that joint. Two that do are two places, `None`; two that do
/// not meet half way. A cylinder crossing a ball at a touch 1e-5 from the
/// ball's pole leaves a piece 1.2e-5 long between the touch and the ball's
/// seam, and the arms at the two ends of it were drawn together half way,
/// off the piece and off the other two arms (generated corpus YS-V 20183).
pub(super) fn weld_place(
    (first, first_met): (Point3, bool),
    (second, second_met): (Point3, bool),
) -> Option<Point3> {
    match (first_met, second_met) {
        (true, true) => None,
        (true, false) => Some(first),
        (false, true) => Some(second),
        (false, false) => Some(first + (second - first) * 0.5),
    }
}

/// True when the closure gap of `record` lies on a boundary of either
/// face: its chart midpoint, put on the surface, within the trim
/// test's boundary band (ten tolerances, measured in space) of the
/// face's loops. The midpoint test of [`gap_leaves_a_face`] cannot
/// decide there, and a gap running along a boundary is no stretch
/// inside both faces: the record's ends are two clip junctions on it,
/// an arc to keep open. Generated corpus YF-V 10090000: a cylinder
/// crossing a frustum at its top rim's touch, a lens on the frustum
/// wall 0.043 across, both ends on the rim, a straight line of the
/// cone's chart; welded at the midpoint once the face pair's median
/// record extent lifted the slop gate over it, it split the cap's
/// record at a vertex the cylinder never had. Read for the self-weld
/// only: two pieces' facing ends may be two traces of one junction on
/// a boundary.
pub(super) fn closure_gap_on_a_boundary(
    a: &BRep,
    b: &BRep,
    record: &IntersectionRecord,
    tolerance: &Tolerance,
) -> bool {
    let on_boundary = |brep: &BRep, face: FaceHandle, uv: &NurbsCurve| {
        let Some(mid) = chart_midpoint(brep, face, uv, true, uv, false) else {
            return false;
        };
        let Some(surface) = brep.faces.get(face).and_then(|f| f.surface.as_ref()) else {
            return false;
        };
        let p = surface.geometry.point_at(mid.x, mid.y);
        brep.point_near_face_boundary(face, &p, 10.0 * tolerance.linear())
    };
    on_boundary(a, record.face_a, &record.curve.curve_uv1)
        || on_boundary(b, record.face_b, &record.curve.curve_uv2)
}
