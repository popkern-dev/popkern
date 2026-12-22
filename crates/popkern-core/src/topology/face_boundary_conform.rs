//! A fitted face meets the edges it is bounded by (FD3 S3,
//! docs/architecture/fixed-resolution.md).
//!
//! A blend's corner cap (a Gregory patch, or a fitted NURBS cap) whose
//! boundary approximates its edge's curve misses it by its fit's error:
//! a single Bezier per side against a circular or conic arc, 1e-7 to
//! 1e-4 at unit scale. The kernel resolves 1e-8, so the cap's boundary
//! is refitted onto the edge (`nurbs_surface::boundary_conform`): the
//! face becomes the cap's exact NURBS form with each straying boundary
//! row fitted through the edge curve's points nearest it, the rows
//! beside it carried along (the cross derivatives, and with them the
//! cap's continuity to its neighbours, unchanged). Only a pcurve lying
//! on a whole side of the face's parameter domain is a boundary this can
//! refit; any other straying fin is left to the tolerance contract.

use crate::geometry::curve::closest_point_in_window;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::nurbs_surface::boundary_conform::{BoundarySide, conform_boundary};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry, SurfaceOnFace};
use crate::geometry::{CurveEval, Point3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle};

/// Samples along a side where a miss is measured.
const SIDE_SAMPLES: usize = 64;

/// How flat (relative to the domain) a pcurve's held coordinate is on an
/// exact iso-line: rounding of its stored constant.
const ISO_FLAT: f64 = 1e-12;

/// How far off a side (a fraction of the domain) a pcurve may stray and
/// still be read as that side.
const SIDE_BAND: f64 = 1e-3;

impl BRep {
    /// Refit every side of `face`'s parameter domain that misses its
    /// edge's curve by more than `allowance` (at least half the linear
    /// tolerance) onto that curve, within a tenth of the tolerance. A
    /// side within the allowance is left for the edge's tolerance stamp:
    /// a refit adds knots beside the boundary, and a certified cap
    /// refitted there no longer certified its seams (KP20, FD3 S3). Applies to Gregory and NURBS faces;
    /// returns the edges whose side was refitted (none when nothing
    /// strayed, or a side would not converge: that side is left as it
    /// was).
    pub fn conform_face_boundaries(&mut self, face: FaceHandle, allowance: f64) -> Vec<EdgeHandle> {
        let Some(on_face) = self.faces.get(face).and_then(|f| f.surface.clone()) else {
            return Vec::new();
        };
        let mut nurbs = match &on_face.geometry {
            SurfaceGeometry::Gregory(_) => {
                on_face.geometry.to_nurbs_in_range((0.0, 1.0), (0.0, 1.0))
            }
            // A closed chart has no side to refit.
            SurfaceGeometry::Nurbs(n)
                if crate::geometry::chart::ChartDescriptor::evaluation_periods_of(
                    &on_face.geometry,
                ) == (None, None) =>
            {
                n.clone()
            }
            _ => return Vec::new(),
        };
        let linear = Tolerance::default().linear();
        // A side within half the tolerance already meets its edge; one
        // within the allowance is the stamp's to cover.
        let half = (0.5 * linear).max(allowance);
        let mut conformed = Vec::new();
        let mut refitted = false;
        for (fin, side) in self.boundary_fins(face, &nurbs) {
            let Some(edge) = self.half_edges.get(fin).map(|h| h.edge) else {
                continue;
            };
            // What the side must meet: a neighbour's exact iso-line where
            // one holds the edge (a strip's trimmed boundary), else the
            // edge's own curve.
            let held = self.neighbour_iso(edge, fin);
            let Some(curve) = held
                .as_ref()
                .map(|h| h.curve.clone())
                .or_else(|| self.edges.get(edge).and_then(|e| e.curve.clone()))
            else {
                continue;
            };
            let (t0, t1) = (
                curve.t_start.min(curve.t_end),
                curve.t_start.max(curve.t_end),
            );
            let start = nurbs.clone();
            let surface = SurfaceGeometry::Nurbs(start.clone());
            let on_side = |s: f64| side_point(&surface, &start, side, s);
            let target = |s: f64| {
                let p = on_side(s);
                let t = closest_point_in_window(&curve.geometry, &p, t0, t1);
                curve.geometry.point_at(t)
            };
            let (a, b) = along_range(&start, side);
            let miss = (0..=SIDE_SAMPLES)
                .map(|k| a + (b - a) * k as f64 / SIDE_SAMPLES as f64)
                .map(|s| on_side(s).distance_to(&target(s)))
                .fold(0.0, f64::max);
            let edge_off = held.is_some()
                && self
                    .edges
                    .get(edge)
                    .and_then(|e| e.curve.as_ref())
                    .is_none_or(|c| c != &curve);
            if miss <= half && !edge_off {
                continue;
            }
            let refit = if miss <= half {
                Some(start.clone())
            } else {
                refitted = true;
                conform_boundary(&start, side, &target, 0.1 * linear)
            };
            if let Some(refit) = refit {
                nurbs = refit;
                conformed.push(edge);
                // The side now passes through the edge: its iso-line is
                // the fin's pcurve, and a neighbour's iso-line the edge's
                // curve.
                self.snap_pcurve_to_side(fin, side, &nurbs);
                if held.is_some() {
                    self.set_edge_curve(edge, Some(curve));
                }
            }
        }
        // The face's own surface is kept unless a side was refitted: a
        // cap whose sides already meet keeps its construction (a Gregory
        // cap rewritten as its NURBS conversion no longer certified its
        // seams; KP20, FD3 S3).
        if refitted {
            self.set_face_surface(
                face,
                Some(SurfaceOnFace {
                    geometry: SurfaceGeometry::Nurbs(nurbs),
                    ..on_face
                }),
            );
        }
        conformed
    }

    /// The fins of `face` whose pcurve runs along a whole side of the
    /// domain of `nurbs`, with that side.
    fn boundary_fins(
        &self,
        face: FaceHandle,
        nurbs: &NurbsSurface,
    ) -> Vec<(HalfEdgeHandle, BoundarySide)> {
        let Some(f) = self.faces.get(face) else {
            return Vec::new();
        };
        let (u0, u1) = domain(&nurbs.knots_u);
        let (v0, v1) = domain(&nurbs.knots_v);
        // A pcurve projected onto a cap that misses its edge strays off
        // the iso-line by about the miss over the cap's size: a band of a
        // thousandth of the domain takes it as the side it stands for.
        let eps_u = SIDE_BAND * (u1 - u0).abs();
        let eps_v = SIDE_BAND * (v1 - v0).abs();
        let mut out = Vec::new();
        let loops: Vec<_> = std::iter::once(f.outer_loop)
            .chain(f.inner_loops.iter().copied())
            .collect();
        let fins: Vec<HalfEdgeHandle> = self
            .half_edges
            .iter()
            .filter(|(_, he)| loops.contains(&he.loop_))
            .map(|(h, _)| h)
            .collect();
        {
            for h in fins {
                let Some(pc) = self.half_edges.get(h).and_then(|he| he.pcurve.as_ref()) else {
                    continue;
                };
                let (a, b) = pc.parameter_range();
                let uv: Vec<_> = (0..=8)
                    .map(|k| pc.point_at(a + (b - a) * k as f64 / 8.0))
                    .collect();
                let all = |pred: &dyn Fn(f64, f64) -> bool| uv.iter().all(|p| pred(p.x, p.y));
                let spans = |vals: Vec<f64>, lo: f64, hi: f64, eps: f64| {
                    let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
                    let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    (min - lo).abs() <= eps && (max - hi).abs() <= eps
                };
                let us: Vec<f64> = uv.iter().map(|p| p.x).collect();
                let vs: Vec<f64> = uv.iter().map(|p| p.y).collect();
                let side = if all(&|u, _| (u - u0).abs() <= eps_u)
                    && spans(vs.clone(), v0, v1, eps_v)
                {
                    Some(BoundarySide::UMin)
                } else if all(&|u, _| (u - u1).abs() <= eps_u) && spans(vs.clone(), v0, v1, eps_v) {
                    Some(BoundarySide::UMax)
                } else if all(&|_, v| (v - v0).abs() <= eps_v) && spans(us.clone(), u0, u1, eps_u) {
                    Some(BoundarySide::VMin)
                } else if all(&|_, v| (v - v1).abs() <= eps_v) && spans(us.clone(), u0, u1, eps_u) {
                    Some(BoundarySide::VMax)
                } else {
                    None
                };
                if let Some(side) = side {
                    out.push((h, side));
                }
            }
        }
        out
    }
}

/// A neighbour's exact iso-line holding an edge, as the edge's curve.
struct HeldIso {
    curve: crate::geometry::curve::CurveOnEdge,
}

impl BRep {
    /// The iso-line of the NURBS face across edge `edge` from fin `fin`,
    /// when that face's fin lies on one exactly (a strip trimmed along
    /// its own parameter): sliced to the fin and run from the edge's
    /// start vertex.
    fn neighbour_iso(&self, edge: EdgeHandle, fin: HalfEdgeHandle) -> Option<HeldIso> {
        let others: Vec<_> = self
            .edge_fins(edge)
            .into_iter()
            .filter(|&h| h != fin)
            .collect();
        let [other] = others.as_slice() else {
            return None;
        };
        let he = self.half_edges.get(*other)?;
        let face = self.faces.get(self.loops.get(he.loop_)?.face)?;
        let SurfaceGeometry::Nurbs(n) = &face.surface.as_ref()?.geometry else {
            return None;
        };
        let pc = he.pcurve.as_ref()?;
        let (a, b) = pc.parameter_range();
        let uv: Vec<_> = (0..=8)
            .map(|k| pc.point_at(a + (b - a) * k as f64 / 8.0))
            .collect();
        let (u0, u1) = domain(&n.knots_u);
        let (v0, v1) = domain(&n.knots_v);
        let flat = |vals: &[f64], span: f64| {
            let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
            let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (max - min <= ISO_FLAT * span.abs().max(1.0)).then_some(0.5 * (min + max))
        };
        let us: Vec<f64> = uv.iter().map(|p| p.x).collect();
        let vs: Vec<f64> = uv.iter().map(|p| p.y).collect();
        let (p0, p1) = (uv[0], uv[uv.len() - 1]);
        let (iso, from, to) = match flat(&us, u1 - u0) {
            Some(u) => (n.iso_curve_at_u(u), p0.y, p1.y),
            None => (n.iso_curve_at_v(flat(&vs, v1 - v0)?), p0.x, p1.x),
        };
        // Run from the edge's start vertex.
        let start = self
            .half_edges
            .get(self.edges.get(edge)?.half_edge)
            .and_then(|h| self.vertices.get(h.origin))?
            .position;
        let geometry = crate::geometry::curve::CurveGeometry::Nurbs(iso);
        let (from, to) = if geometry.point_at(from).distance_to(&start)
            <= geometry.point_at(to).distance_to(&start)
        {
            (from, to)
        } else {
            (to, from)
        };
        let sliced = geometry.to_nurbs_in_range((from, to));
        let (t_start, t_end) = sliced.parameter_range();
        Some(HeldIso {
            curve: crate::geometry::curve::CurveOnEdge {
                geometry: crate::geometry::curve::CurveGeometry::Nurbs(sliced),
                t_start,
                t_end,
            },
        })
    }

    /// Replace fin `h`'s pcurve with the iso-line of `side` between its
    /// ends' parameters along it (a pcurve projected onto the cap before
    /// its refit strayed off the side).
    fn snap_pcurve_to_side(&mut self, h: HalfEdgeHandle, side: BoundarySide, nurbs: &NurbsSurface) {
        let Some(old) = self.half_edges.get(h).and_then(|he| he.pcurve.clone()) else {
            return;
        };
        let (a, b) = old.parameter_range();
        let (p, q) = (old.point_at(a), old.point_at(b));
        let (u0, u1) = domain(&nurbs.knots_u);
        let (v0, v1) = domain(&nurbs.knots_v);
        let (cu, cv) = (|x: f64| x.clamp(u0, u1), |y: f64| y.clamp(v0, v1));
        let (start, end) = match side {
            BoundarySide::UMin => ((u0, cv(p.y)), (u0, cv(q.y))),
            BoundarySide::UMax => ((u1, cv(p.y)), (u1, cv(q.y))),
            BoundarySide::VMin => ((cu(p.x), v0), (cu(q.x), v0)),
            BoundarySide::VMax => ((cu(p.x), v1), (cu(q.x), v1)),
        };
        let pcurve = crate::geometry::pcurve::Pcurve {
            geometry: crate::geometry::pcurve::PcurveGeometry::Linear { start, end },
            t_start: old.t_start,
            t_end: old.t_end,
        };
        self.set_fin_pcurve(h, Some(pcurve));
    }
}

/// A knot vector's parameter range.
fn domain(knots: &[f64]) -> (f64, f64) {
    (
        knots.first().copied().unwrap_or(0.0),
        knots.last().copied().unwrap_or(1.0),
    )
}

/// The range of the parameter that runs along `side`.
fn along_range(s: &NurbsSurface, side: BoundarySide) -> (f64, f64) {
    match side {
        BoundarySide::UMin | BoundarySide::UMax => domain(&s.knots_v),
        BoundarySide::VMin | BoundarySide::VMax => domain(&s.knots_u),
    }
}

/// The point at `s` along `side`.
fn side_point(
    surface: &SurfaceGeometry,
    s_nurbs: &NurbsSurface,
    side: BoundarySide,
    s: f64,
) -> Point3 {
    let (u0, u1) = domain(&s_nurbs.knots_u);
    let (v0, v1) = domain(&s_nurbs.knots_v);
    match side {
        BoundarySide::UMin => surface.point_at(u0, s),
        BoundarySide::UMax => surface.point_at(u1, s),
        BoundarySide::VMin => surface.point_at(s, v0),
        BoundarySide::VMax => surface.point_at(s, v1),
    }
}
