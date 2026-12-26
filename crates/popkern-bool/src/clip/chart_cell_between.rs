//! Crossings hidden between two of a clip's samples.
//!
//! The windows of a curve in a chart cell are found from its verdicts at
//! evenly spaced parameters, and two crossings between neighbouring
//! samples leave both with one verdict: a curve cutting across a face's
//! corner lies on the face for as short a stretch as it likes. One face
//! then keeps the piece and its mate on the other operand does not, or
//! the same curve sampled from its other end keeps it (a rounded block's
//! corner cut 3.4e-6 long by a ball 3e-3 across; TR-V 5571). Where the
//! boundary may pass between two samples, the interval is halved until a
//! station reads the other side, or the boundary is seen to pass clear.

use popkern_core::geometry::PortableMath;
use popkern_core::geometry::nurbs_curve::NurbsCurve;

use super::{ChartCell, RingRun};

type Uv = (f64, f64);

/// Halvings of one sampling interval: the curve's sag off its chord falls
/// fourfold with each, to rounding within these.
const HALVINGS: usize = 24;
/// A part of an arc this share of the whole, or more, is not worth reading
/// apart from it.
const WORTH_CUTTING: f64 = 0.75;

/// Stations between `ts` (kept, in order) where the boundary passes the
/// curve twice within one interval, each with the nudge it is read under:
/// `nudges` for the samples given, none for those added. Intervals riding
/// the boundary (a nudge at either end) have their verdict already.
pub(super) fn with_hidden_crossings(
    cell: &ChartCell,
    curve_uv: &NurbsCurve,
    ts: &[f64],
    nudges: &[Option<Uv>],
) -> (Vec<f64>, Vec<Option<Uv>>) {
    let mut stations = Vec::with_capacity(ts.len());
    let mut kept = Vec::with_capacity(ts.len());
    for (i, (&t, &nudge)) in ts.iter().zip(nudges).enumerate() {
        if i > 0 && nudge.is_none() && nudges[i - 1].is_none() {
            let from = Station::at(cell, curve_uv, ts[i - 1]);
            let to = Station::at(cell, curve_uv, t);
            if from.inside == to.inside {
                hidden(cell, curve_uv, (from, to), HALVINGS, &mut stations);
                kept.resize(stations.len(), None);
            }
        }
        stations.push(t);
        kept.push(nudge);
    }
    (stations, kept)
}

/// A parameter of the curve, its chart point, and whether it lies in the
/// cell.
#[derive(Clone, Copy)]
struct Station {
    t: f64,
    uv: Uv,
    inside: bool,
}

impl Station {
    fn at(cell: &ChartCell, curve_uv: &NurbsCurve, t: f64) -> Self {
        use popkern_core::geometry::curve::CurveEval as _;
        let q = curve_uv.point_at(t);
        Self {
            t,
            uv: (q.x, q.y),
            inside: cell.contains(q.x, q.y),
        }
    }
}

/// Add to `found` a station of the other verdict between two of the same,
/// if the boundary comes within the curve's own sag of the chord between
/// them.
fn hidden(
    cell: &ChartCell,
    curve_uv: &NurbsCurve,
    (from, to): (Station, Station),
    halvings: usize,
    found: &mut Vec<f64>,
) {
    let mid = Station::at(cell, curve_uv, 0.5 * (from.t + to.t));
    if mid.inside != from.inside {
        found.push(mid.t);
        return;
    }
    let chord = (to.uv.0 - from.uv.0, to.uv.1 - from.uv.1);
    let off = (
        mid.uv.0 - 0.5 * (from.uv.0 + to.uv.0),
        mid.uv.1 - 0.5 * (from.uv.1 + to.uv.1),
    );
    // The mid sample read a symmetric arc's sag; twice it holds a lopsided one.
    let sag = 2.0 * off.0.phypot(off.1);
    let folded = cell.fold(mid.uv.0, mid.uv.1);
    let start = (
        from.uv.0 + folded.0 - mid.uv.0,
        from.uv.1 + folded.1 - mid.uv.1,
    );
    let (near, mut crossed) = boundary_along(cell, start, chord, sag);
    if !near {
        return;
    }
    // Between two crossings of the chord the curve is on the other side.
    crossed.sort_by(f64::total_cmp);
    for pair in crossed.windows(2) {
        let t = from.t + (to.t - from.t) * 0.5 * (pair[0] + pair[1]);
        if Station::at(cell, curve_uv, t).inside != from.inside {
            found.push(t);
            return;
        }
    }
    if halvings == 0 || !(from.t < mid.t && mid.t < to.t) {
        return;
    }
    hidden(cell, curve_uv, (from, mid), halvings - 1, found);
    hidden(cell, curve_uv, (mid, to), halvings - 1, found);
}

/// Whether the cell's boundary comes within `sag` (and its own) of the
/// segment from `start` along `chord`, and the fractions of the segment at
/// which it crosses it. A boundary within the cell's band of a segment
/// bowing less than that rides it, and hides no cut.
fn boundary_along(cell: &ChartCell, start: Uv, chord: Uv, sag: f64) -> (bool, Vec<f64>) {
    let len = chord.0.phypot(chord.1);
    let mut near = false;
    let mut crossed = Vec::new();
    if len <= 0.0 {
        return (near, crossed);
    }
    let along = (chord.0 / len, chord.1 / len);
    // Boundary points as (along the segment, off it).
    let local = |p: Uv| {
        let d = (p.0 - start.0, p.1 - start.1);
        (d.0 * along.0 + d.1 * along.1, along.0 * d.1 - along.1 * d.0)
    };
    for run in cell.runs() {
        for k in 0..run.samples.len().saturating_sub(1) {
            let Some(piece) = beside(run, k, local, len, sag) else {
                continue;
            };
            near |= sag + piece.sag > cell.band;
            let (a, b) = piece.ends;
            if (a.1 > 0.0) != (b.1 > 0.0) {
                let s = (a.0 + a.1 / (a.1 - b.1) * (b.0 - a.0)) / len;
                if (0.0..=1.0).contains(&s) {
                    crossed.push(s);
                }
            }
        }
    }
    (near, crossed)
}

/// A piece of the boundary beside a segment: its ends in the segment's
/// frame, and how far it bows between them.
struct Beside {
    ends: (Uv, Uv),
    sag: f64,
}

/// The part of `run`'s arc over its chord `k` that passes within `sag` (and
/// its own) of the segment of length `len`, `local` reading points in the
/// segment's frame. The arc is chorded again over the part alone until that
/// stops shortening it: a bow falls with the square of the length, so a
/// short segment is not read near an arc for the bow of its whole chord.
fn beside(run: &RingRun, k: usize, local: impl Fn(Uv) -> Uv, len: f64, sag: f64) -> Option<Beside> {
    let whole = run.sags.get(k).copied().unwrap_or(0.0);
    let n = run.samples.len().saturating_sub(1).max(1) as f64;
    let point = |f: f64| {
        let q = run
            .pcurve
            .point_at(run.t0 + (run.t1 - run.t0) * (k as f64 + f) / n);
        (q.x, q.y)
    };
    let anchor = point(0.0);
    let head = run.samples[k];
    let shifted = |p: Uv| local((p.0 + head.0 - anchor.0, p.1 + head.1 - anchor.1));
    let (mut lo, mut hi) = (0.0, 1.0);
    let mut ends = (local(head), local(run.samples[k + 1]));
    loop {
        let own = whole * (hi - lo) * (hi - lo);
        let reach = sag + own;
        let (f, g) = within(ends, (-reach, len + reach), (-reach, reach))?;
        // The arc's parameter may run ahead of its chord's by as much as
        // it bows: a quarter more either side.
        let width = hi - lo;
        let pad = 0.25 * (g - f) + own / (ends.1.0 - ends.0.0).phypot(ends.1.1 - ends.0.1);
        let part = (
            lo + width * (f - pad).max(0.0),
            lo + width * (g + pad).min(1.0),
        );
        if whole == 0.0 || !pad.is_finite() || part.1 - part.0 > WORTH_CUTTING * width {
            return Some(Beside { ends, sag: own });
        }
        (lo, hi) = part;
        ends = (shifted(point(lo)), shifted(point(hi)));
    }
}

/// The fractions between which the segment `a` to `b` lies in the box `x`
/// by `y`, if it enters it.
fn within((a, b): (Uv, Uv), x: Uv, y: Uv) -> Option<(f64, f64)> {
    let (mut f, mut g) = (0.0_f64, 1.0_f64);
    for (from, to, (low, high)) in [(a.0, b.0, x), (a.1, b.1, y)] {
        let run = to - from;
        if run == 0.0 {
            if from < low || from > high {
                return None;
            }
            continue;
        }
        let (p, q) = ((low - from) / run, (high - from) / run);
        f = f.max(p.min(q));
        g = g.min(p.max(q));
    }
    (f <= g).then_some((f, g))
}

#[cfg(test)]
#[path = "chart_cell_between_tests.rs"]
mod tests;
