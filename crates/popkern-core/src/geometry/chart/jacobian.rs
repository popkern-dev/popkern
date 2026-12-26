//! Where a chart's own derivatives can be read, and where beside a pole to
//! read them instead.

use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Whether the chart is regular at `uv`: `|S_u × S_v|` against the
/// larger partial's square, so a pole (one partial vanishing, as
/// `sin v` does at a sphere's) reads singular at any radius.
///
/// Beside a pole the curvature read in the chart is rounding over the
/// share's square: at 5e-9 a ball's touch on another's read as a crossing
/// (PK-1428). A share under `POLE_ZONE` that is a pole's, growing on the
/// way out of it, is singular too; one that stays (a thin rod's angle
/// against its length) is the chart's own scale.
pub(crate) fn regular(s: &SurfaceGeometry, uv: (f64, f64)) -> bool {
    const SINGULAR: f64 = 1e-8;
    const POLE_ZONE: f64 = 1e-5;
    let share = |uv: (f64, f64)| {
        let (su, sv) = s.first_partials(uv.0, uv.1);
        let big = su.length().max(sv.length());
        if big > 0.0 {
            su.cross(&sv).length() / (big * big)
        } else {
            0.0
        }
    };
    let here = share(uv);
    here > POLE_ZONE || (here > SINGULAR && share(beside(s, uv, BESIDE)) <= 10.0 * here)
}

/// The share of a chart's range beside a pole at which it is read.
pub(crate) const BESIDE: f64 = 1e-3;

/// Whether the direction whose partial vanishes at the pole `uv` is u.
pub(crate) fn collapsed_along_u(s: &SurfaceGeometry, uv: (f64, f64)) -> bool {
    let (su, sv) = s.first_partials(uv.0, uv.1);
    su.length() <= sv.length()
}

/// The parameter `fraction` of the range from `uv` across the direction
/// whose partial is the smaller: out of a pole, were `uv` one.
pub(crate) fn beside(s: &SurfaceGeometry, uv: (f64, f64), fraction: f64) -> (f64, f64) {
    let (u_range, v_range) = s.parameter_range();
    let off = |t: f64, (lo, hi): (f64, f64)| {
        let step = if lo.is_finite() && hi.is_finite() {
            fraction * (hi - lo)
        } else {
            fraction
        };
        if t - step >= lo { t - step } else { t + step }
    };
    if collapsed_along_u(s, uv) {
        (uv.0, off(uv.1, v_range))
    } else {
        (off(uv.0, u_range), uv.1)
    }
}

/// Whether the chart at `uv` stands so near a pole that a short step in
/// space turns it: one parameter moves the point a hundredth as fast as the
/// other, or slower.
pub(crate) fn turns_within_a_step(s: &SurfaceGeometry, uv: (f64, f64)) -> bool {
    const SLOWER: f64 = 1e-2;
    let (su, sv) = s.first_partials(uv.0, uv.1);
    let (a, b) = (su.length(), sv.length());
    a.min(b) <= SLOWER * a.max(b)
}

/// The parameters of the place `at` as a curve through `from` reaches it: at
/// a pole, where every value of the parameter round it is the one point, on
/// the meridian of `from`; elsewhere `at`.
pub(crate) fn reached_from(s: &SurfaceGeometry, at: (f64, f64), from: (f64, f64)) -> (f64, f64) {
    const AT_POLE: f64 = 1e-10;
    let (su, sv) = s.first_partials(at.0, at.1);
    let (a, b) = (su.length(), sv.length());
    if a <= AT_POLE * b {
        (from.0, at.1)
    } else if b <= AT_POLE * a {
        (at.0, from.1)
    } else {
        at
    }
}

/// [`beside`] where the chart is singular at `uv` (a pole); `None` at a
/// regular `uv`.
pub(crate) fn beside_degenerate_jacobian(
    s: &SurfaceGeometry,
    uv: (f64, f64),
    fraction: f64,
) -> Option<(f64, f64)> {
    (!regular(s, uv)).then(|| beside(s, uv, fraction))
}
