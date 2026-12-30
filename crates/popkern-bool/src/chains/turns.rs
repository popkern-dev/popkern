//! Where a curve passes from one turn of a many-turn face to the next.
//!
//! A thread's root is one face winding several turns between two helices,
//! its seam an edge only in the unthreaded strip below the thread. The
//! helices are cut wherever they pass over the seam's line, so the walk of
//! the face can take it a turn at a time. A curve crossing that line where no
//! edge lies on it needs the same cut, or it holds two turns together (a
//! tap's flat end: one curve across the line, two turns in one piece). Such a
//! face may have no seam edge left, the strip that had it cut away: its turns
//! begin at the chart's zero then, where its helices are cut and the walk
//! starts each (an M5 tapped hole's wall, met by the far side of the block).

use popkern_core::geometry::chart::{ChartDescriptor, ops::wrap_into};
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::topology::{BRep, FaceHandle};

use super::Side;
use super::passes::Run;
use crate::clip::clip_curve_wrapped;

/// Halvings of a bracket: down to the last bit of the parameter.
const HALVINGS: usize = 60;

/// Parts of a chart's or a curve's range under which two places in it are one.
const ONE_PLACE: f64 = 1e-6;

/// The line of a face's chart where one turn of it ends and the next begins,
/// its seam's, where the seam covers only part of the face's height.
#[derive(Debug, Clone, Copy)]
struct TurnLine {
    u: f64,
    period: f64,
    /// The heights the seam covers: a curve there crosses an edge.
    seam: (f64, f64),
}

impl TurnLine {
    fn of(side: &Side<'_>) -> Option<Self> {
        // A free-form face's chart is one turn.
        if side.surface.is_free_form() {
            return None;
        }
        let period = ChartDescriptor::evaluation_periods_of(side.surface).0?;
        let Some((u, lo, hi)) = upright_seam(side.brep, side.face, period) else {
            let winds = turns_wound(side.brep, side.face) > period * (1.0 + ONE_PLACE);
            // No height is covered.
            return winds.then_some(Self {
                u: 0.0,
                period,
                seam: (f64::INFINITY, f64::NEG_INFINITY),
            });
        };
        let (_, (v0, v1)) = side.brep.face_trim_uv_window(side.face)?;
        let margin = ONE_PLACE * (v1 - v0).abs();
        (lo > v0 + margin || hi < v1 - margin).then_some(Self {
            u,
            period,
            seam: (lo, hi),
        })
    }

    /// The parameters inside `uv`, a curve in the chart, where it crosses the
    /// line clear of the seam.
    fn crossings(&self, uv: &NurbsCurve) -> Vec<f64> {
        let (t0, t1) = uv.parameter_range();
        let turn = |t: f64| ((uv.point_at(t).x - self.u) / self.period).floor();
        let read: Vec<(f64, f64)> = Run::new(uv).parameters().map(|t| (t, turn(t))).collect();
        let mut out = Vec::new();
        for w in read.windows(2) {
            let ((mut from, mut here), (to, there)) = (w[0], w[1]);
            // A straight chart curve may pass several turns between stations.
            while here != there {
                let (mut lo, mut hi) = (from, to);
                for _ in 0..HALVINGS {
                    let mid = 0.5 * (lo + hi);
                    if turn(mid) == here {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let v = uv.point_at(hi).y;
                let clear = (hi - t0).min(t1 - hi) > ONE_PLACE * (t1 - t0);
                if clear && !(self.seam.0..=self.seam.1).contains(&v) {
                    out.push(hi);
                }
                if hi >= to {
                    break;
                }
                (from, here) = (hi, turn(hi));
            }
        }
        out
    }
}

/// Where a face's seam stands in its chart and the heights it covers, if it
/// runs straight up.
fn upright_seam(brep: &BRep, face: FaceHandle, period: f64) -> Option<(f64, f64, f64)> {
    let mut seam: Option<(f64, f64, f64)> = None;
    for h in brep.face_fins(face) {
        let mate = brep.mate(h).and_then(|m| brep.half_edges.get(m));
        if mate.and_then(|m| brep.loops.get(m.loop_)).map(|l| l.face) != Some(face) {
            continue;
        }
        let Some(pcurve) = brep.half_edges[h].pcurve.as_ref() else {
            continue;
        };
        let (t0, t1) = pcurve.parameter_range();
        let (a, b) = (pcurve.point_at(t0), pcurve.point_at(t1));
        if (a.x - b.x).abs() < ONE_PLACE * period && a.y != b.y {
            let (lo, hi) = (a.y.min(b.y), a.y.max(b.y));
            seam = Some(seam.map_or((wrap_into(a.x, 0.0, period), lo, hi), |s| {
                (s.0, s.1.min(lo), s.2.max(hi))
            }));
        }
    }
    seam
}

/// How far round its chart the outline of a face goes, whole turns and all.
fn turns_wound(brep: &BRep, face: FaceHandle) -> f64 {
    let (mut at, mut lo, mut hi) = (0.0_f64, 0.0_f64, 0.0_f64);
    let Some(outline) = brep.faces.get(face).map(|f| f.outer_loop) else {
        return 0.0;
    };
    for h in brep.loop_cycle(outline) {
        let Some(uv) = brep.half_edges.get(h).and_then(|f| f.pcurve.as_ref()) else {
            return 0.0;
        };
        let (t0, t1) = uv.parameter_range();
        at += uv.point_at(t1).x - uv.point_at(t0).x;
        (lo, hi) = (lo.min(at), hi.max(at));
    }
    hi - lo
}

/// The turn lines of the two faces of a pair.
pub(super) struct TurnLines([Option<TurnLine>; 2]);

impl TurnLines {
    pub fn of(sides: [Side<'_>; 2]) -> Self {
        Self([TurnLine::of(&sides[0]), TurnLine::of(&sides[1])])
    }

    /// `piece` cut where it passes to another turn of either face. A closed
    /// one is walked whole.
    pub fn cut(&self, piece: CurveOnSurface) -> Vec<CurveOnSurface> {
        if piece.is_closed {
            return vec![piece];
        }
        let charts = [&piece.curve_uv1, &piece.curve_uv2];
        let mut at: Vec<f64> = (self.0.iter().zip(charts))
            .filter_map(|(line, uv)| Some(line.as_ref()?.crossings(uv)))
            .flatten()
            .collect();
        if at.is_empty() {
            return vec![piece];
        }
        at.sort_by(f64::total_cmp);
        let (t0, t1) = piece.curve_3d.parameter_range();
        let stops: Vec<f64> = [t0].into_iter().chain(at).chain([t1]).collect();
        let parts: Option<Vec<CurveOnSurface>> = stops
            .windows(2)
            .map(|w| {
                Some(CurveOnSurface {
                    curve_3d: clip_curve_wrapped(&piece.curve_3d, w[0], w[1])?,
                    curve_uv1: clip_curve_wrapped(&piece.curve_uv1, w[0], w[1])?,
                    curve_uv2: clip_curve_wrapped(&piece.curve_uv2, w[0], w[1])?,
                    is_closed: false,
                    account: piece.account_between(w[0], w[1]),
                })
            })
            .collect();
        parts.unwrap_or_else(|| vec![piece])
    }
}

#[cfg(test)]
#[path = "turns_tests.rs"]
mod tests;
