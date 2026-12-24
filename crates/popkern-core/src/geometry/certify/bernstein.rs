//! Interval Bernstein and B-spline primitives.
//!
//! Coefficients are `[Interval; D]` homogeneous tuples (`D = 4` for
//! surfaces, `D = 3` for pcurves). Everything runs in outward-rounded
//! interval arithmetic, so each output encloses the exact coefficient
//! of the exact input.
//!
//! Enclosure principle: a polynomial restricted to a parameter
//! interval, written in the Bernstein basis over that interval, lies
//! in the convex hull of its coefficients, so the coefficient hull is
//! a rigorous enclosure of its range there.

use popkern_math::interval::Interval;
use std::ops::Div;

/// A homogeneous coefficient tuple.
pub type Coef<const D: usize> = [Interval; D];

fn lerp<const D: usize>(a: &Coef<D>, b: &Coef<D>, t: Interval) -> Coef<D> {
    lerp_weighted(a, b, t, Interval::point(1.0) - t)
}

/// `(1 − t)·a + t·b` with `one_minus = 1 − t` precomputed.
fn lerp_weighted<const D: usize>(
    a: &Coef<D>,
    b: &Coef<D>,
    t: Interval,
    one_minus: Interval,
) -> Coef<D> {
    let mut out = *a;
    for k in 0..D {
        out[k] = one_minus * a[k] + t * b[k];
    }
    out
}

/// One de Casteljau pass of `net` at `t` in place, keeping one side:
/// `out` receives the left sub-net (`keep_left`) or the right one,
/// coefficient for coefficient as [`de_casteljau_split`] builds it.
fn de_casteljau_side<const D: usize>(
    net: &[Coef<D>],
    t: Interval,
    keep_left: bool,
    work: &mut Vec<Coef<D>>,
    out: &mut Vec<Coef<D>>,
) {
    let n = net.len();
    let one_minus = Interval::point(1.0) - t;
    work.clear();
    work.extend_from_slice(net);
    out.clear();
    out.push(if keep_left { work[0] } else { work[n - 1] });
    for level in 1..n {
        for i in 0..n - level {
            work[i] = lerp_weighted(&work[i], &work[i + 1], t, one_minus);
        }
        out.push(if keep_left {
            work[0]
        } else {
            work[n - 1 - level]
        });
    }
    if !keep_left {
        out.reverse();
    }
}

/// Scratch buffers for [`restrict_into`], reused across calls so the
/// per-interval restriction of every partial net allocates nothing.
#[derive(Debug, Clone, Default)]
pub struct RestrictScratch<const D: usize> {
    work: Vec<Coef<D>>,
    half: Vec<Coef<D>>,
}

/// [`restrict`] into `out` (cleared first) using `scratch`: the same
/// arithmetic, operation for operation, without allocating.
pub fn restrict_into<const D: usize>(
    net: &[Coef<D>],
    alpha: Interval,
    beta: Interval,
    scratch: &mut RestrictScratch<D>,
    out: &mut Vec<Coef<D>>,
) {
    if net.len() == 1 || beta.hi() - alpha.lo() <= POINT_BOX_WIDTH {
        let point = de_casteljau_point_with(net, alpha.hull(beta), &mut scratch.work);
        out.clear();
        out.push(point);
        return;
    }
    let one = Interval::point(1.0);
    let RestrictScratch { work, half } = scratch;
    if beta.lo() >= 1.0 - alpha.hi() {
        de_casteljau_side(net, beta, true, work, half);
        de_casteljau_side(half, alpha / beta, false, work, out);
    } else {
        de_casteljau_side(net, alpha, false, work, half);
        de_casteljau_side(half, (beta - alpha) / (one - alpha), true, work, out);
    }
}

/// Blossom of the B-spline segment on knot span `span` (so
/// `knots[span] ≤ knots[span + 1]`, with `ctrl` the `degree + 1`
/// control points `span − degree ..= span`) at the arguments `args`
/// (length `degree`), by de Boor's algorithm with one argument per
/// level.
pub fn bspline_blossom<const D: usize>(
    degree: usize,
    knots: &[f64],
    span: usize,
    ctrl: &[Coef<D>],
    args: &[f64],
) -> Coef<D> {
    let mut work: Vec<Coef<D>> = ctrl.to_vec();
    for (r, &t) in args.iter().enumerate().take(degree) {
        let level = r + 1;
        for i in (level..=degree).rev() {
            let k = span - degree + i;
            let (left, right) = (knots[k], knots[k + degree + 1 - level]);
            let alpha = (Interval::point(t) - Interval::point(left))
                .div(Interval::point(right) - Interval::point(left));
            work[i] = lerp(&work[i - 1], &work[i], alpha);
        }
    }
    work[degree]
}

/// Bernstein coefficients of the B-spline segment on knot span `span`
/// over `[knots[span], knots[span + 1]]`: blossom values at
/// `(a^{degree − j}, b^{j})`.
pub fn bspline_span_to_bernstein<const D: usize>(
    degree: usize,
    knots: &[f64],
    span: usize,
    ctrl: &[Coef<D>],
) -> Vec<Coef<D>> {
    let (a, b) = (knots[span], knots[span + 1]);
    (0..=degree)
        .map(|j| {
            let args: Vec<f64> = (0..degree)
                .map(|r| if r < degree - j { a } else { b })
                .collect();
            bspline_blossom(degree, knots, span, ctrl, &args)
        })
        .collect()
}

/// Bernstein coefficients of the derivative of a degree-`n`
/// polynomial on an interval of width `span_width`:
/// `n · (c_{i+1} − c_i) / span_width`.
pub fn derivative_net<const D: usize>(net: &[Coef<D>], span_width: Interval) -> Vec<Coef<D>> {
    let n = net.len().saturating_sub(1);
    let factor = Interval::point(n as f64).div(span_width);
    net.windows(2)
        .map(|w| {
            let mut out = w[0];
            for k in 0..D {
                out[k] = (w[1][k] - w[0][k]) * factor;
            }
            out
        })
        .collect()
}

/// De Casteljau at a (possibly interval) local parameter `t`,
/// returning the value and the left and right sub-nets.
fn de_casteljau_split<const D: usize>(
    net: &[Coef<D>],
    t: Interval,
) -> (Vec<Coef<D>>, Vec<Coef<D>>) {
    let n = net.len();
    let mut work = net.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.push(work[0]);
    right.push(work[n - 1]);
    for level in 1..n {
        for i in 0..n - level {
            work[i] = lerp(&work[i], &work[i + 1], t);
        }
        left.push(work[0]);
        right.push(work[n - 1 - level]);
    }
    right.reverse();
    (left, right)
}

/// Enclosure of the net's polynomial at local parameter `t`.
pub fn de_casteljau_point<const D: usize>(net: &[Coef<D>], t: Interval) -> Coef<D> {
    de_casteljau_point_with(net, t, &mut Vec::new())
}

/// [`de_casteljau_point`] reusing `work`.
///
/// The value at the middle of `t`, plus the slope over all of `t` times
/// the way from there (the mean value theorem). Blending `(1 − t)·a + t·b`
/// with `t` an interval forgets that the two weights sum to one, and
/// widens the answer by the size of the coefficients however little they
/// differ: a height of 1.8 m that does not change came out 2.9e-8 m wide
/// over a parameter known to 1.6e-12 (PK-1451). Here the width follows
/// the slope.
fn de_casteljau_point_with<const D: usize>(
    net: &[Coef<D>],
    t: Interval,
    work: &mut Vec<Coef<D>>,
) -> Coef<D> {
    let middle = Interval::point(t.mid());
    work.clear();
    work.extend_from_slice(net);
    let mut value = collapse(work, middle);
    if net.len() == 1 || t.width() == 0.0 {
        return value;
    }
    let step = |w: &[Coef<D>]| -> Coef<D> { std::array::from_fn(|k| w[1][k] - w[0][k]) };
    let slope = if t.lo() >= 0.0 && t.hi() <= 1.0 {
        // Within the net the slope is a blend of the steps, so their hull
        // holds it; `t` is short enough here that a closer one gains
        // nothing.
        let mut steps = net.windows(2).map(step);
        let first = steps.next().unwrap_or([Interval::ZERO; D]);
        steps.fold(first, |hull, s| std::array::from_fn(|k| hull[k].hull(s[k])))
    } else {
        work.clear();
        work.extend(net.windows(2).map(step));
        collapse(work, t)
    };
    let away = (t - middle).scale((net.len() - 1) as f64);
    for (value, slope) in value.iter_mut().zip(slope) {
        *value = *value + slope * away;
    }
    value
}

/// De Casteljau's triangle over `work` at `t`, down to its one value.
fn collapse<const D: usize>(work: &mut [Coef<D>], t: Interval) -> Coef<D> {
    let one_minus = Interval::point(1.0) - t;
    let n = work.len();
    for level in 1..n {
        for i in 0..n - level {
            work[i] = lerp_weighted(&work[i], &work[i + 1], t, one_minus);
        }
    }
    work[0]
}

/// Local-parameter width below which a box is enclosed by one
/// interval evaluation instead of a restricted net: its value and slope
/// enclose the range tightly for such a box, and re-parameterizing a
/// near-point box is ill-conditioned.
pub(super) const POINT_BOX_WIDTH: f64 = 1e-9;

/// Enclosure net of the polynomial over the local interval
/// `[alpha, beta]` (endpoints given as enclosures), whose hull
/// encloses its range there.
///
/// - A near-point box returns the single interval value
///   over `alpha ∪ beta`.
/// - Otherwise the net is split at one end and re-split at the other
///   end's ratio, choosing the order whose ratio denominator
///   (`beta` or `1 − alpha`) is at least ½ — the other order divides
///   by a possibly tiny interval (measured: a pcurve on the `u = 0`
///   patch edge gave `alpha/beta ∈ [−2, −0.5]` and a weight hull
///   containing zero).
pub fn restrict<const D: usize>(net: &[Coef<D>], alpha: Interval, beta: Interval) -> Vec<Coef<D>> {
    if net.len() == 1 || beta.hi() - alpha.lo() <= POINT_BOX_WIDTH {
        return vec![de_casteljau_point(net, alpha.hull(beta))];
    }
    let one = Interval::point(1.0);
    if beta.lo() >= 1.0 - alpha.hi() {
        // [0, 1] → [0, β] (left part), then [0, β] → [α/β, 1] (right).
        let (left, _) = de_casteljau_split(net, beta);
        let (_, inner) = de_casteljau_split(&left, alpha / beta);
        inner
    } else {
        // [0, 1] → [α, 1] (right part), then → [0, (β−α)/(1−α)] (left).
        let (_, right) = de_casteljau_split(net, alpha);
        let (inner, _) = de_casteljau_split(&right, (beta - alpha) / (one - alpha));
        inner
    }
}

/// Component-wise hull of every coefficient.
pub fn hull<const D: usize>(net: &[Coef<D>]) -> Coef<D> {
    let mut out = net[0];
    for c in net.iter().skip(1) {
        for k in 0..D {
            out[k] = out[k].hull(c[k]);
        }
    }
    out
}

/// Local parameter enclosure `(x − a) / (b − a)` of a float `x` in a
/// knot span `[a, b]`.
pub fn local_param(x: f64, a: f64, b: f64) -> Interval {
    (Interval::point(x) - Interval::point(a)).div(Interval::point(b) - Interval::point(a))
}
