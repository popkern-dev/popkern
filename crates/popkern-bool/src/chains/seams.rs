//! Where a face's curves cross its own seam.
//!
//! A seam lies in its face, so wherever it meets another face one of the
//! two faces' curves runs over it, and across it: the two curves lie on one
//! surface. That is well placed however shallow the faces cross, where
//! solving the seam against the other surface is not. Beside a tangent
//! crossing the seam runs over two arms a millimetre or less apart, both
//! within hardly more than the resolution of the other face, and the solver
//! gave one of them: the ball's face was cut by a curve round its pole
//! that never crossed its seam, and the walk of it fell apart (corpus SB-V).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry, WindowProjection};
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

use super::passes::Run;
use crate::intersect::IntersectionRecord;
use crate::intersect_edge_face::EdgeFaceHit;
use crate::intersect_edge_face::faces_of_edge;

/// Halvings of a bracket: down to the last bit of the parameter.
const HALVINGS: usize = 60;

/// Places between two crossings read to tell whether they are one.
const BETWEEN: usize = 8;

/// `hits` with every place a record crosses a seam of the face it lies on.
/// Where the solver's own hit stands in the stretch the seam lies on the
/// other face, the crossing stands for it: solved against a surface it runs
/// level with, the seam's hit stood 2e-7 from the curve crossing there, and
/// the curve never crossed the seam.
pub(crate) fn with_seam_crossings(
    mut hits: Vec<EdgeFaceHit>,
    records: &[IntersectionRecord],
    (a, b): (&BRep, &BRep),
    tolerance: &Tolerance,
) -> Vec<EdgeFaceHit> {
    let mut placed = vec![false; hits.len()];
    for (owner, other, of_a) in [(a, b, true), (b, a, false)] {
        for (edge, face) in seams(owner) {
            let Some(seam) = Laid::of(owner, edge, face) else {
                continue;
            };
            for r in records {
                let (on, met) = if of_a {
                    (r.face_a, r.face_b)
                } else {
                    (r.face_b, r.face_a)
                };
                if on != face {
                    continue;
                }
                let Some(surface) = other.faces.get(met).and_then(|f| f.surface.as_ref()) else {
                    continue;
                };
                let surface = &surface.geometry;
                let reach = tolerance.linear_reach() + r.curve.account.certainty.gap();
                for t in seam.crossings(&r.curve.curve_3d, reach) {
                    let point = seam.curve.point_at(t);
                    let Some(uv) = surface.closest_point(&point) else {
                        continue;
                    };
                    let hit = EdgeFaceHit {
                        edge,
                        face: met,
                        point,
                        t_edge: t,
                        uv,
                        edge_of_a: of_a,
                    };
                    let here = |h: &EdgeFaceHit| (h.edge, h.face, h.edge_of_a) == (edge, met, of_a);
                    let near = tolerance.linear_reach();
                    if let Some(k) = hits
                        .iter()
                        .position(|h| here(h) && h.point.distance_to(&point) <= near)
                    {
                        placed[k] = true;
                    } else if let Some(k) = (0..hits.len()).find(|&k| {
                        !placed[k]
                            && here(&hits[k])
                            && seam.one_place(hits[k].t_edge, t, surface, reach)
                    }) {
                        hits[k] = hit;
                        placed[k] = true;
                    } else {
                        hits.push(hit);
                        placed.push(true);
                    }
                }
            }
        }
    }
    hits
}

/// The edges of `brep` with one face on both sides.
fn seams(brep: &BRep) -> Vec<(EdgeHandle, FaceHandle)> {
    brep.edges
        .iter()
        .filter_map(|(e, _)| match faces_of_edge(brep, e)? {
            (f, g) if f == g => Some((e, f)),
            _ => None,
        })
        .collect()
}

/// A curve lying in a surface other curves of that surface may run over.
pub(crate) struct Laid<'a> {
    curve: &'a CurveGeometry,
    range: (f64, f64),
    surface: &'a SurfaceGeometry,
}

/// A point of a record beside the seam.
#[derive(Clone, Copy)]
struct Beside {
    /// How far to the left of the seam it stands, read on the surface.
    left: f64,
    /// How far it stands from it.
    off: f64,
    /// The seam's parameter nearest it.
    t: f64,
}

impl<'a> Laid<'a> {
    fn of(brep: &'a BRep, edge: EdgeHandle, face: FaceHandle) -> Option<Self> {
        let curve = brep.edges.get(edge)?.curve.as_ref()?;
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let range = (curve.t_start, curve.t_end);
        Some(Self::on(surface, &curve.geometry, range))
    }

    /// `curve` over `range`, lying in `surface`.
    pub fn on(surface: &'a SurfaceGeometry, curve: &'a CurveGeometry, range: (f64, f64)) -> Self {
        Self {
            curve,
            range: (range.0.min(range.1), range.0.max(range.1)),
            surface,
        }
    }

    /// This curve's parameters where `record` runs from one side of it to the
    /// other. One that ends on it ends there: no crossing.
    pub fn crossings(&self, record: &NurbsCurve, reach: f64) -> Vec<f64> {
        let window = WindowProjection::new(self.curve, self.range.0, self.range.1);
        let beside = |s: f64| -> Option<Beside> {
            let p = record.point_at(s);
            let t = window.closest(&p);
            let foot = self.curve.point_at(t);
            let (u, v) = self.surface.closest_point(&foot)?;
            let left = self
                .surface
                .normal_at(u, v)
                .cross(&self.curve.derivative_at(t, 1))
                .normalized()?;
            Some(Beside {
                left: (p - foot).dot(&left),
                off: p.distance_to(&foot),
                t,
            })
        };
        let run = Run::new(record);
        // Read where it stands clear of the seam: a station on it, the knot of
        // a ring standing there, belongs to neither side.
        // One farther off than twice its steps either way is not measured: no
        // curve crosses the seam in either.
        let stations: Vec<(f64, Point3)> =
            run.parameters().map(|s| (s, record.point_at(s))).collect();
        let clear = |k: usize| {
            let p = &stations[k].1;
            let beside = [k.checked_sub(1), Some(k + 1)].into_iter().flatten();
            let steps = beside.filter_map(|j| Some(stations.get(j)?.1.distance_to(p)));
            window.no_nearer_than(p) > reach + 2.0 * steps.fold(0.0, f64::max)
        };
        let read: Vec<(f64, Option<Beside>)> = (0..stations.len())
            .map(|k| (stations[k].0, (!clear(k)).then(|| beside(stations[k].0))))
            .map(|(s, x)| (s, x.flatten()))
            .filter(|(_, x)| x.is_none_or(|x| x.off > reach))
            .collect();
        let mut found = Vec::new();
        let mut cross = |from: (f64, Beside), to: (f64, Beside)| {
            if from.1.off <= reach || to.1.off <= reach || from.1.left * to.1.left >= 0.0 {
                return;
            }
            let (mut lo, mut hi, mut last) = (from.0, to.0, to.1);
            for _ in 0..HALVINGS {
                let mid = 0.5 * (lo + hi);
                let Some(m) = beside(mid) else {
                    return;
                };
                last = m;
                if m.left * from.1.left > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            // On a closed surface the sides change over again opposite it.
            if last.off <= reach {
                found.push(last.t);
            }
        };
        for w in read.windows(2) {
            let [(s0, Some(x)), (s1, Some(y))] = *w else {
                continue;
            };
            if x.left * y.left < 0.0 {
                cross((s0, x), (s1, y));
                continue;
            }
            // Over it and back between two stations: nearest in between.
            let step = record.point_at(s0).distance_to(&record.point_at(s1));
            if x.off.min(y.off) > step {
                continue;
            }
            let side = x.left.signum();
            let (mut lo, mut hi) = (s0, s1);
            for _ in 0..HALVINGS {
                let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                let (Some(m), Some(n)) = (beside(p), beside(q)) else {
                    break;
                };
                let over = [(p, m), (q, n)]
                    .into_iter()
                    .find(|(_, z)| z.left * side < 0.0);
                if let Some(over) = over {
                    cross((s0, x), over);
                    cross(over, (s1, y));
                    break;
                }
                // Too short a stretch left to come to the seam from here.
                let left = record.point_at(lo).distance_to(&record.point_at(hi));
                if m.off.min(n.off) > reach + 2.0 * left {
                    break;
                }
                if m.left * side < n.left * side {
                    hi = q;
                } else {
                    lo = p;
                }
            }
        }
        found
    }

    /// Whether the seam lies on `surface` from `a` to `b`: two places it
    /// can't be told apart at.
    fn one_place(&self, a: f64, b: f64, surface: &SurfaceGeometry, reach: f64) -> bool {
        (0..=BETWEEN).all(|k| {
            let p = self.curve.point_at(a + (b - a) * k as f64 / BETWEEN as f64);
            surface
                .closest_point(&p)
                .is_some_and(|(u, v)| surface.point_at(u, v).distance_to(&p) <= reach)
        })
    }
}

#[cfg(test)]
#[path = "seams_tests.rs"]
mod tests;
