//! What of a curve the two faces keep: the stretches of its chain on both,
//! and those that part one face alone.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;

use super::piece_end::set_endpoint_3d_uv;
use super::{Chain, ChainDeclined, Lying, PairTrims, Side, Stretch};
use crate::clip::clip_curve_wrapped;

/// An end nearer its place than this part of the resolution is on it.
const ON_PLACE: f64 = 0.01;
/// A curve cut to the two faces it was made from.
pub(crate) struct Trimmed {
    /// The pieces both faces keep.
    pub kept: Vec<CurveOnSurface>,
}

/// Cuts `curve` to `sides`.
pub(crate) fn trimmed(
    curve: &CurveOnSurface,
    sides: [Side<'_>; 2],
    trims: &PairTrims,
    tolerance: &Tolerance,
) -> Result<Trimmed, ChainDeclined> {
    let chain = Chain::of(curve, sides, trims, tolerance)?;
    if popkern_core::trace::trace_enabled("chain") {
        chain.trace(curve, sides);
    }
    let kept = chain
        .runs()
        .iter()
        .filter(|run| !run.lying.contains(&Lying::Outside))
        .filter_map(|run| chain.piece(curve, sides, run))
        .flat_map(|piece| trims.turns.cut(piece))
        .collect();
    Ok(Trimmed { kept })
}

impl Chain {
    /// The stretches, those that lie alike either side of a cut joined: the
    /// curve only touches the boundary there.
    fn runs(&self) -> Vec<Stretch> {
        let mut runs: Vec<Stretch> = Vec::new();
        for s in &self.stretches {
            match (runs.last_mut(), s.ends) {
                (Some(r), Some([_, to])) if r.lying == s.lying => {
                    r.range.1 = s.range.1;
                    if let Some(ends) = &mut r.ends {
                        ends[1] = to;
                    }
                }
                _ => runs.push(*s),
            }
        }
        // A closed curve's last stretch goes on into its first.
        if let [first, .., last] = runs[..]
            && let (Some([start, end]), Some([from, to])) = (first.ends, last.ends)
            && to == start
            && first.lying == last.lying
        {
            let period = last.range.1 - first.range.0;
            runs[0] = Stretch {
                ends: Some([from, end]),
                range: (last.range.0, first.range.1 + period),
                lying: first.lying,
            };
            runs.pop();
        }
        runs
    }

    /// The piece of `curve` along `run`, its ends on their places; the whole
    /// curve where nothing parts it.
    fn piece(
        &self,
        curve: &CurveOnSurface,
        sides: [Side<'_>; 2],
        run: &Stretch,
    ) -> Option<CurveOnSurface> {
        let (t0, t1) = curve.curve_3d.parameter_range();
        let (from, to) = run.range;
        let ends = match run.ends {
            Some([s, e]) if s != e => [s, e],
            _ => return Some(curve.clone()),
        };
        if !curve.is_closed && ends == [0, self.cuts.len() - 1] && from <= t0 && to >= t1 {
            let mut whole = curve.clone();
            self.pin(&mut whole, ends, sides);
            return Some(whole);
        }
        // A stretch wholly past the closure starts the curve anew.
        let (from, to) = match from >= t1 {
            true => (from - (t1 - t0), to - (t1 - t0)),
            false => (from, to),
        };
        let mut piece = CurveOnSurface {
            curve_3d: clip_curve_wrapped(&curve.curve_3d, from, to)?,
            curve_uv1: clip_curve_wrapped(&curve.curve_uv1, from, to)?,
            curve_uv2: clip_curve_wrapped(&curve.curve_uv2, from, to)?,
            is_closed: false,
            account: curve.account_between(from, to),
        };
        self.pin(&mut piece, ends, sides);
        Some(piece)
    }

    /// Puts the ends of `piece` on the places they were cut at.
    fn pin(&self, piece: &mut CurveOnSurface, ends: [usize; 2], sides: [Side<'_>; 2]) {
        let tolerance = Tolerance::default();
        for (cut, end) in ends.into_iter().zip([false, true]) {
            let place: Point3 = self.cuts[cut].point;
            let (t0, t1) = piece.curve_3d.parameter_range();
            let now = piece.curve_3d.point_at(if end { t1 } else { t0 });
            if now.distance_to(&place) > ON_PLACE * tolerance.linear() {
                let [a, b] = sides;
                set_endpoint_3d_uv(piece, end, place, a.surface, b.surface, &tolerance);
            }
        }
    }

    fn trace(&self, curve: &CurveOnSurface, sides: [Side<'_>; 2]) {
        eprintln!(
            "  [chain] {:?} x {:?} closed={} range {:?}",
            sides[0].face,
            sides[1].face,
            curve.is_closed,
            curve.curve_3d.parameter_range()
        );
        for c in &self.cuts {
            let p = c.point;
            eprintln!(
                "    cut t={:.9} {:?} ({:.9},{:.9},{:.9}) off {:.1e}",
                c.t,
                c.kind,
                p.x,
                p.y,
                p.z,
                curve.curve_3d.point_at(c.t).distance_to(&p)
            );
        }
        for s in &self.stretches {
            eprintln!("    stretch {:?} {:?}", s.range, s.lying);
        }
    }
}
