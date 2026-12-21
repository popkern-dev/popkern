//! The record's signed side of a boundary edge, read off the edge's
//! own pcurve, for the duplicate-report collapse (PK-1311).
//!
//! Where a record crosses a boundary edge at a shallow angle the
//! curve x curve intersector reports the crossing several times, spread
//! along the record by up to `tol / sin θ` (a cone crossing a cap's rim
//! at 0.025 rad: four reports over 9.8e-6 of the record's span at one
//! crossing, fourteen over 1.2e-5 at the next). The collapse decided
//! whether such a group flips in/out with the face's polygon containment,
//! whose sagitta band swallows a lens a few 1e-5 deep: a record leaving
//! a cap's rim and rejoining it 0.0098 further on (a lens 7e-5 deep, the
//! cone crossing the rim three times beside a tangent crossing, scene 80)
//! read outside on both sides of each crossing, the groups kept their
//! reports, the clip kept the excursion outside the rim, and the walk ran
//! that piece out and back (a loop-successor decline).
//!
//! Here a group is the run of same-edge reports between which the record
//! stays within the tangency band of the edge in 3D (one crossing's
//! spread, however wide in the parameter), and its flip is the record's
//! signed side of the edge's pcurve (fitted within a ten-thousandth of
//! the tolerance) just past the group at both ends, read only where the
//! probe lies beyond the linear reach of the edge in 3D: within it the
//! record is on the edge (PK-1131) and its side is no evidence. Non-
//! periodic charts only: a periodic boundary's pcurve branch need not
//! share the record's, so its side is no chart-local fact there (the
//! polygon decides, as before).

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

use super::clip_uv::UvCrossing;

/// Bisection steps locating a spread group's sign change.
const SIDE_BISECTIONS: usize = 60;

/// The boundary edges' tight pcurves on one face, for side readings.
pub(super) struct EdgeSides<'a> {
    surface: &'a SurfaceGeometry,
    curve_uv: &'a NurbsCurve,
    pcurves: Vec<(HalfEdgeHandle, NurbsCurve)>,
    tolerance: &'a Tolerance,
}

impl<'a> EdgeSides<'a> {
    /// The sides of the edges `crossings` report on; `None` on a periodic
    /// chart or a face without a surface or a uv boundary.
    pub(super) fn new(
        brep: &'a BRep,
        face: FaceHandle,
        curve_uv: &'a NurbsCurve,
        crossings: &[UvCrossing],
        tolerance: &'a Tolerance,
    ) -> Option<Self> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let (pu, pv) =
            popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        if pu.is_some() || pv.is_some() {
            return None;
        }
        let boundary = crate::clip::face_uv_boundary(brep, face)?;
        let mut pcurves: Vec<(HalfEdgeHandle, NurbsCurve)> = Vec::new();
        for c in crossings {
            if pcurves.iter().any(|(h, _)| *h == c.boundary_he) {
                continue;
            }
            if let Some((h, pc)) = boundary.iter().find(|(h, _)| *h == c.boundary_he) {
                pcurves.push((
                    *h,
                    super::clip_crossing_reports::tight_nurbs(pc, surface, tolerance),
                ));
            }
        }
        Some(Self {
            surface,
            curve_uv,
            pcurves,
            tolerance,
        })
    }

    fn pcurve(&self, he: HalfEdgeHandle) -> Option<&NurbsCurve> {
        self.pcurves.iter().find(|(h, _)| *h == he).map(|(_, p)| p)
    }

    /// The record's signed side of edge `he` at its parameter `t`, the
    /// 3D distance from the edge there, and the edge's parameter.
    fn side(&self, he: HalfEdgeHandle, t: f64) -> Option<(f64, f64, f64)> {
        let pcurve = self.pcurve(he)?;
        let q = self.curve_uv.point_at(t);
        let tb = crate::curve_projection::project_onto_curve_dense(pcurve, &q)?;
        let (b, tan) = (pcurve.point_at(tb), pcurve.tangent_at(tb));
        let s = tan.x * (q.y - b.y) - tan.y * (q.x - b.x);
        let d = self
            .surface
            .point_at(q.x, q.y)
            .distance_to(&self.surface.point_at(b.x, b.y));
        Some((s, d, tb))
    }

    /// Whether consecutive same-edge reports `a`, `b` are one crossing's
    /// spread: the record between them stays within the edge's tangency
    /// band in 3D.
    pub(super) fn joined(&self, a: &UvCrossing, b: &UvCrossing) -> bool {
        a.boundary_he == b.boundary_he
            && self.pcurve(a.boundary_he).is_some_and(|pc| {
                !super::clip_crossing_reports::pair_parts(
                    self.surface,
                    pc,
                    self.curve_uv,
                    &[a.clone(), b.clone()],
                    self.tolerance,
                )
            })
    }

    /// Whether the record is on opposite sides of edge `he` at `before`
    /// and `after`; `None` when either reading lies within the linear
    /// reach of the edge or on it.
    pub(super) fn flips(&self, he: HalfEdgeHandle, before: f64, after: f64) -> Option<bool> {
        let reach = self.tolerance.linear_reach();
        let (sa, da, _) = self.side(he, before)?;
        let (sb, db, _) = self.side(he, after)?;
        if da <= reach || db <= reach || sa == 0.0 || sb == 0.0 {
            return None;
        }
        Some(sa.signum() != sb.signum())
    }

    /// The run of reports from `i` that is one crossing's spread (same
    /// edge, the record within the edge's band between consecutive ones,
    /// at least two) when the record lies on opposite sides of the edge
    /// just past it: the index past the run and its one crossing (the
    /// bisected sign change of a spread run, else its first report).
    /// `None` otherwise: a run on one side (a graze, a record along the
    /// edge) or one whose sides cannot be read keeps the collapse's
    /// per-parameter rule and the tuned clip arms that read its reports.
    /// `window` is the record's parameter range.
    pub(super) fn collapse_spread(
        &self,
        crossings: &[UvCrossing],
        i: usize,
        window: (f64, f64),
    ) -> Option<(usize, UvCrossing)> {
        let mut end = i + 1;
        while end < crossings.len() && self.joined(&crossings[end - 1], &crossings[end]) {
            end += 1;
        }
        if end - i < 2 {
            return None;
        }
        let he = crossings[i].boundary_he;
        let (lo, hi) = (crossings[i].t_curve, crossings[end - 1].t_curve);
        let prev = if i > 0 {
            crossings[i - 1].t_curve
        } else {
            window.0
        };
        let next = crossings.get(end).map_or(window.1, |c| c.t_curve);
        let (before, after) = (0.5 * (prev + lo), 0.5 * (hi + next));
        if !self.flips(he, before, after)? {
            return None;
        }
        let spread = hi - lo >= (window.1 - window.0).abs() * 1e-5;
        let at = if spread {
            self.sign_change(he, (before, after))?
        } else {
            crossings[i].clone()
        };
        Some((end, at))
    }

    /// The crossing of edge `he` where the record's side changes between
    /// `before` and `after` (sides already known to differ), bisected.
    pub(super) fn sign_change(
        &self,
        he: HalfEdgeHandle,
        (mut a, mut b): (f64, f64),
    ) -> Option<UvCrossing> {
        let sa = self.side(he, a)?.0;
        for _ in 0..SIDE_BISECTIONS {
            let m = 0.5 * (a + b);
            if self.side(he, m)?.0.signum() == sa.signum() {
                a = m;
            } else {
                b = m;
            }
        }
        let t = 0.5 * (a + b);
        Some(UvCrossing {
            t_curve: t,
            boundary_he: he,
            t_boundary: self.side(he, t)?.2,
        })
    }
}

/// Doublings of the step beyond a crossing looking for a decisive side.
const SIDE_STEPS: usize = 48;

/// An open record's windows when its crossings certify their own
/// alternation (PK-1311): with three or more crossings and a record not
/// measured transversal the clip kept the hull from the first to the
/// last, on the premise that the record runs inside between them. A
/// record leaving a cap's rim, running 1.4 outside it and rejoining it
/// tangentially (a V crossing on the rim, scene 93) kept that excursion,
/// and the walk turned back on it at the rim. Here each crossing is a
/// side flip of its own edge's pcurve, read stepping from it toward each
/// neighbour (no farther than halfway) at the first point beyond the
/// linear reach of the edge in space: then the record changes in/out at
/// every crossing and nowhere else, and the dense banded containment of
/// the intervals' interior points says which alternation holds. Any
/// crossing unread or not flipping (a graze, a record along the edge:
/// the boundary-running traces the hull serves, PK-114), no decisive
/// verdict, or one contradicting the alternation keeps the old arms
/// (`None`). Closed records and periodic charts are left to them.
pub(super) fn certified_clip(
    brep: &BRep,
    face: FaceHandle,
    curve_uv: &NurbsCurve,
    crossings: &[UvCrossing],
    is_closed: bool,
) -> Option<super::clip_uv::UvClipResult> {
    if is_closed || crossings.len() < 3 {
        return None;
    }
    let kernel = Tolerance::default();
    let sides = EdgeSides::new(brep, face, curve_uv, crossings, &kernel)?;
    let (t0, t1) = curve_uv.parameter_range();
    let mut ts: Vec<f64> = vec![t0];
    for (k, c) in crossings.iter().enumerate() {
        let prev = ts[ts.len() - 1];
        let next = crossings.get(k + 1).map_or(t1, |n| n.t_curve);
        if !(prev < c.t_curve && c.t_curve < next) {
            return None;
        }
        let step = (t1 - t0) * 1e-9;
        let before = sides.decisive_side(c.boundary_he, c.t_curve, prev, step)?;
        let after = sides.decisive_side(c.boundary_he, c.t_curve, next, step)?;
        if before == after {
            return None;
        }
        ts.push(c.t_curve);
    }
    ts.push(t1);
    // Interval k is inside iff k % 2 == parity; the decisive verdicts
    // of its interior points vote, and none may contradict.
    let verdict = Containment::new(brep, face, sides.surface, curve_uv)?;
    let mut parity: Option<usize> = None;
    for (k, w) in ts.windows(2).enumerate() {
        for f in [0.25, 0.5, 0.75] {
            let q = curve_uv.point_at(w[0] + (w[1] - w[0]) * f);
            let Some(inside) = verdict.inside(q) else {
                continue;
            };
            let p = if inside { k % 2 } else { (k + 1) % 2 };
            if parity.is_some_and(|q| q != p) {
                return None;
            }
            parity = Some(p);
        }
    }
    let parity = parity?;
    let windows: Vec<(f64, f64)> = ts
        .windows(2)
        .enumerate()
        .filter(|(k, _)| k % 2 == parity)
        .map(|(_, w)| (w[0], w[1]))
        .collect();
    if popkern_core::trace::trace_enabled("clip") {
        eprintln!(
            "    [uvclip-certified] {face:?} {} crossings certified as flips -> windows {windows:?}",
            crossings.len()
        );
    }
    Some(if windows.is_empty() {
        super::clip_uv::UvClipResult::Outside
    } else {
        super::clip_uv::UvClipResult::Windows(windows)
    })
}

/// Polygon containment trusted only where the point stands off every
/// boundary edge, read on its tight pcurve in space, by more than the
/// clip's band and twice the containment polygon's own deviation from
/// the edges: the sampled band reads a point on a rim between samples
/// (0.054 from the nearest on a radius 1.1) as off it, and the polygon's
/// sagitta (1.3e-3 there) swallows a lens a few 1e-6 deep.
struct Containment<'a> {
    brep: &'a BRep,
    face: FaceHandle,
    surface: &'a SurfaceGeometry,
    edges: Vec<NurbsCurve>,
    margin: f64,
}

/// Samples per edge of the containment polygon.
const POLYGON_DENSITY: usize = 64;

impl<'a> Containment<'a> {
    fn new(
        brep: &'a BRep,
        face: FaceHandle,
        surface: &'a SurfaceGeometry,
        curve_uv: &NurbsCurve,
    ) -> Option<Self> {
        let boundary = crate::clip::face_uv_boundary(brep, face)?;
        let mut deviation: f64 = 0.0;
        let mut edges = Vec::with_capacity(boundary.len());
        for (_, pc) in &boundary {
            let (a, b) = pc.parameter_range();
            if !(a.is_finite() && b.is_finite()) {
                return None;
            }
            let at = |i: usize| pc.point_at(a + (b - a) * i as f64 / POLYGON_DENSITY as f64);
            for i in 0..POLYGON_DENSITY {
                let (p, q) = (at(i), at(i + 1));
                let m = pc.point_at(a + (b - a) * (i as f64 + 0.5) / POLYGON_DENSITY as f64);
                let chord = surface.point_at(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
                deviation = deviation.max(surface.point_at(m.x, m.y).distance_to(&chord));
            }
            edges.push(super::clip_crossing_reports::tight_nurbs(
                pc,
                surface,
                &Tolerance::default(),
            ));
        }
        let band = super::clip_uv_band::UvBand::of(brep, face, curve_uv);
        Some(Self {
            brep,
            face,
            surface,
            edges,
            margin: band.length.max(2.0 * deviation),
        })
    }

    /// Whether `q` lies inside the face; `None` within the margin of
    /// its boundary.
    fn inside(&self, q: popkern_core::geometry::Point3) -> Option<bool> {
        let at = self.surface.point_at(q.x, q.y);
        for pc in &self.edges {
            let tb = crate::curve_projection::project_onto_curve_dense(pc, &q)?;
            let b = pc.point_at(tb);
            if at.distance_to(&self.surface.point_at(b.x, b.y)) <= self.margin {
                return None;
            }
        }
        Some(
            crate::split_inner_loop::point_inside_face_region_uv_with_density(
                self.brep,
                self.face,
                q,
                &Tolerance::default(),
                POLYGON_DENSITY,
            ),
        )
    }
}

impl<'a> EdgeSides<'a> {
    /// The sides of the one edge `c` crosses, its pcurve moved by whole
    /// periods onto the record there: read beside that crossing alone, so a
    /// periodic chart's branch is known.
    pub(super) fn at_crossing(
        brep: &'a BRep,
        face: FaceHandle,
        curve_uv: &'a NurbsCurve,
        c: &UvCrossing,
        tolerance: &'a Tolerance,
    ) -> Option<Self> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let boundary = crate::clip::face_uv_boundary(brep, face)?;
        let (_, pc) = boundary.iter().find(|(h, _)| *h == c.boundary_he)?;
        let mut pcurve = super::clip_crossing_reports::tight_nurbs(pc, surface, tolerance);
        let (pu, pv) =
            popkern_core::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        let (q, b) = (curve_uv.point_at(c.t_curve), pc.point_at(c.t_boundary));
        let shift = |d: f64, period: Option<f64>| period.map_or(0.0, |p| p * (d / p).round());
        let (du, dv) = (shift(q.x - b.x, pu), shift(q.y - b.y, pv));
        for p in &mut pcurve.control_points {
            p.x += du;
            p.y += dv;
        }
        Some(Self {
            surface,
            curve_uv,
            pcurves: vec![(c.boundary_he, pcurve)],
            tolerance,
        })
    }

    /// Whether the record passes from one side of the edge to the other at
    /// `c`, each side read beyond the linear reach of it within `window`.
    pub(super) fn crosses(&self, c: &UvCrossing, (t0, t1): (f64, f64)) -> Option<bool> {
        let step = (t1 - t0) * 1e-9;
        // A limit as far again as the end: the reading may go to the end.
        let before = self.decisive_side(c.boundary_he, c.t_curve, 2.0 * t0 - c.t_curve, step)?;
        let after = self.decisive_side(c.boundary_he, c.t_curve, 2.0 * t1 - c.t_curve, step)?;
        Some(before != after)
    }
}

impl EdgeSides<'_> {
    /// The record's side of edge `he` stepping from `from` toward
    /// `limit` (no farther than halfway), at the first point beyond the
    /// linear reach of the edge in space.
    fn decisive_side(&self, he: HalfEdgeHandle, from: f64, limit: f64, step: f64) -> Option<f64> {
        let reach = self.tolerance.linear_reach();
        let room = 0.5 * (limit - from);
        let mut h = step.copysign(room);
        for _ in 0..SIDE_STEPS {
            if h.abs() > room.abs() {
                h = room;
            }
            let (s, d, _) = self.side(he, from + h)?;
            if d > reach {
                return (s != 0.0).then_some(s.signum());
            }
            if h == room {
                return None;
            }
            h *= 2.0;
        }
        None
    }
}

#[cfg(test)]
#[path = "clip_crossing_side_tests.rs"]
mod tests;
