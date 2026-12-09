//! Exact containment beside a chart cell's boundary.
//!
//! The cell's ring chords each boundary pcurve in a fixed number of
//! steps, and even-odd containment against the chords is exact for the
//! chord polygon. The face differs from that polygon only in the lens
//! between each chord and the arc it chords. A point is decided by the
//! chords, then flipped once for each lens it lies in, read against the
//! pcurve itself: on the chord's one side and the arc's other.
//!
//! At ×1000 scale a torus face's 730-long edge chorded in 32 steps sags
//! about 10 in its chart's image: a record dipping less than that
//! across the edge between two crossings reads inside the chord polygon
//! throughout, and the clip keeps one window across the dip. Densifying
//! the ring shrinks the sag but never removes it; the lens test is
//! exact at any scale, at the cost of a projection only for points
//! within a chord's sag of it. (Scene 557 was first read as this case;
//! the probe found the record crossing a hole instead,
//! `chart_cell_ring`. The unit tests here hold the lens to a circle
//! chorded in 32 steps.)

use popkern_core::geometry::PortableMath;
use popkern_core::geometry::pcurve::Pcurve;

use super::{ChartCell, RingRun};

/// Safety factor on a chord's measured sag: the pcurve is read at three
/// interior points of each chord, and its farthest point may lie
/// between them.
const SAG_SAFETY: f64 = 1.5;

/// The sag of each chord of a run (`samples[k]` to `samples[k + 1]`):
/// the farthest the pcurve strays from the chord's line, read at a
/// quarter, half and three quarters of the chord's parameter interval
/// and taken with [`SAG_SAFETY`]. The samples carry the ring's
/// whole-period shifts, so the pcurve is read shifted onto them.
pub(super) fn chord_sags(samples: &[(f64, f64)], pcurve: &Pcurve, t0: f64, t1: f64) -> Vec<f64> {
    let n = samples.len().saturating_sub(1).max(1) as f64;
    let param = |k: f64| t0 + (t1 - t0) * k / n;
    samples
        .windows(2)
        .enumerate()
        .map(|(k, w)| {
            let (a, b) = (w[0], w[1]);
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let len = dx.phypot(dy);
            if len <= 0.0 || !len.is_finite() {
                return 0.0;
            }
            let anchor = pcurve.point_at(param(k as f64));
            let shift = (a.0 - anchor.x, a.1 - anchor.y);
            [0.25, 0.5, 0.75]
                .into_iter()
                .map(|f| {
                    let p = pcurve.point_at(param(k as f64 + f));
                    let (px, py) = (p.x + shift.0 - a.0, p.y + shift.1 - a.1);
                    (dx * py - dy * px).abs() / len
                })
                .fold(0.0, f64::max)
                * SAG_SAFETY
        })
        .collect()
}

impl ChartCell {
    /// Whether the folded point `(fu, fv)` lies in an odd number of the
    /// lenses between the ring's chords and their arcs: the parity that
    /// turns the chord polygon's even-odd verdict into the face's.
    pub(super) fn lens_parity(&self, fu: f64, fv: f64) -> bool {
        let mut odd = false;
        for run in self.runs() {
            for (k, w) in run.samples.windows(2).enumerate() {
                let sag = run.sags.get(k).copied().unwrap_or(0.0);
                if sag > 0.0 && in_lens(run, k, (w[0], w[1]), sag, (fu, fv)) {
                    odd = !odd;
                }
            }
        }
        odd
    }
}

/// Whether `q` lies in the lens between chord `k` of `run` (from `a` to
/// `b`) and its arc: within the chord's sag of it, with its foot on the
/// arc inside the chord's parameter interval, and on opposite sides of
/// the chord and of the arc.
fn in_lens(
    run: &RingRun,
    k: usize,
    (a, b): ((f64, f64), (f64, f64)),
    sag: f64,
    q: (f64, f64),
) -> bool {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    if l2 <= 0.0 {
        return false;
    }
    let s = (((q.0 - a.0) * dx + (q.1 - a.1) * dy) / l2).clamp(0.0, 1.0);
    let (cx, cy) = (a.0 + s * dx - q.0, a.1 + s * dy - q.1);
    if cx.phypot(cy) > sag {
        return false;
    }
    let chord_side = dx * (q.1 - a.1) - dy * (q.0 - a.0);
    let n = run.samples.len().saturating_sub(1).max(1) as f64;
    let param = |x: f64| run.t0 + (run.t1 - run.t0) * x / n;
    let (lo, hi) = (param(k as f64), param(k as f64 + 1.0));
    let (b_lo, b_hi) = (lo.min(hi), lo.max(hi));
    let anchor = run.pcurve.point_at(lo);
    let shift = (a.0 - anchor.x, a.1 - anchor.y);
    // The foot of q on the arc: Newton on (p(t) − q) · p′(t) = 0 from
    // the chord's own foot, kept inside the chord's interval.
    let mut t = param(k as f64 + s);
    for _ in 0..24 {
        let p = run.pcurve.point_at(t);
        let d = run.pcurve.tangent_at(t);
        let (rx, ry) = (p.x + shift.0 - q.0, p.y + shift.1 - q.1);
        let speed2 = d.x * d.x + d.y * d.y;
        if speed2 <= 0.0 || !speed2.is_finite() {
            return false;
        }
        let step = (rx * d.x + ry * d.y) / speed2;
        t = (t - step).clamp(b_lo, b_hi);
        if step.abs() <= 1.0e-14 * (b_hi - b_lo).abs().max(1e-300) {
            break;
        }
    }
    // A foot at the chord's end is a ring sample, where chord and arc
    // meet: no lens there.
    let span = (b_hi - b_lo).abs();
    if t <= b_lo + 1.0e-9 * span || t >= b_hi - 1.0e-9 * span {
        return false;
    }
    let p = run.pcurve.point_at(t);
    let d = run.pcurve.tangent_at(t);
    // The arc runs the chord's way (both from samples[k] to [k + 1]).
    let arc_side = d.x * (q.1 - p.y - shift.1) - d.y * (q.0 - p.x - shift.0);
    let dir = if hi >= lo { 1.0 } else { -1.0 };
    chord_side * arc_side * dir < 0.0
}
