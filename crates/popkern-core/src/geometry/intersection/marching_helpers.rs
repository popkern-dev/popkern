//! Small helpers for the marching loop: parameter wrapping, normal
//! estimation near singularities, tangent-plane basis construction,
//! and tangent-point direction search.
//!
//! Split out of `marching.rs` to keep the parent under the 500-line cap.

use super::MarchSample;
use super::marching_span::{CubicArc, Heading, Span, coordinates};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;
use std::f64::consts::TAU;

/// Whether a query window covers at least one full period of its
/// axis. The relative slack absorbs a full-circle face whose window
/// endpoints were computed a few ULPs short of the period.
pub(crate) fn window_covers_period(u_range: (f64, f64), period: f64) -> bool {
    let span = u_range.1 - u_range.0;
    period.is_finite() && period > 0.0 && span >= period * (1.0 - 1e-9)
}

/// Wrap a periodic parameter to the representative, modulo the TRUE
/// period, that lies in (or nearest to) the query window
/// `[u_range.0, u_range.1]`.
///
/// A wrap is only honest when it is an isometry of the surface: every
/// representative `u + k·period` is the same surface point. The
/// wrap therefore never uses any other modulus. Windows covering at
/// least one period (the boolean solvers pad 50%) land in
/// `[u_range.0, u_range.0 + period)`: wrapping modulo the padded span
/// let a cone trace run 1.5 laps with zero seam jumps (PK-460,
/// chamfered rod). Sub-period windows take the representative
/// nearest the window, so a sample just outside one edge stays just
/// outside THAT edge for [`exits_window`] to stop the march: the
/// former span-modulus wrap teleported it to the opposite edge — a
/// different surface point 0.2 away on a fillet torus corner — and
/// the march oscillated between the two preimages for its whole
/// 200k-step budget (PK-572).
///
/// Non-periodic axes (`period == None`), degenerate windows, and
/// non-finite inputs return `u` unchanged.
pub(crate) fn wrap_parameter(u: f64, u_range: (f64, f64), period: Option<f64>) -> f64 {
    let Some(p) = period else {
        return u;
    };
    let span = u_range.1 - u_range.0;
    if span <= 0.0 || !u.is_finite() || !span.is_finite() || !p.is_finite() || p <= 0.0 {
        return u;
    }
    // Modular arithmetic instead of a while loop: bounded work for
    // extreme values.
    let wrapped = u_range.0 + crate::geometry::chart::ops::wrap_into(u - u_range.0, 0.0, p);
    if wrapped <= u_range.1 || window_covers_period(u_range, p) {
        return wrapped;
    }
    // In the gap (u_range.1, u_range.0 + p): pick the nearer edge's
    // representative.
    let below = wrapped - p;
    if u_range.0 - below < wrapped - u_range.1 {
        below
    } else {
        wrapped
    }
}

/// `sample` with each periodic coordinate wrapped to its window
/// ([`wrap_parameter`]), `windows` and `periods` by surface, (u, v) each.
pub(super) fn wrap_sample(
    sample: &mut MarchSample,
    [w1, w2]: [((f64, f64), (f64, f64)); 2],
    [p1, p2]: super::marching_rebranch::MarchPeriods,
) {
    sample.u1 = wrap_parameter(sample.u1, w1.0, p1.0);
    sample.v1 = wrap_parameter(sample.v1, w1.1, p1.1);
    sample.u2 = wrap_parameter(sample.u2, w2.0, p2.0);
    sample.v2 = wrap_parameter(sample.v2, w2.1, p2.1);
}

/// Whether a wrapped parameter has left its query window along an
/// axis the window bounds: every non-periodic axis, and periodic axes
/// whose window covers less than one period (a partial-arc face's
/// azimuth, a fillet torus's minor-angle strip). Full-period windows
/// on periodic axes never exit — the wrap keeps them inside.
pub(super) fn exits_window(u: f64, u_range: (f64, f64), period: Option<f64>) -> bool {
    if let Some(p) = period
        && window_covers_period(u_range, p)
    {
        return false;
    }
    u < u_range.0 || u > u_range.1
}

/// `window` as a march is held to it: unbounded on an axis no trace leaves
/// it along (see [`exits_window`]).
pub(super) fn bounded_window(window: (f64, f64), period: Option<f64>) -> (f64, f64) {
    match period {
        Some(p) if window_covers_period(window, p) => (f64::NEG_INFINITY, f64::INFINITY),
        _ => window,
    }
}

/// How near the curve laid over a step, from one sample and its heading to
/// the next, passes `p`; the chord where a heading is lost.
pub(super) fn distance_over_step(
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    from: (&MarchSample, Option<Heading>),
    to: (&MarchSample, Option<Heading>),
    p: &Point3,
) -> f64 {
    if let (Some(a), Some(b)) = (from.1, to.1) {
        let span = Span {
            surfaces,
            holds: super::marching_rules::Holds::Crossing,
            from: (from.0, a),
            to: (to.0, b),
        };
        return span.distance_to(p);
    }
    let chord = to.0.point - from.0.point;
    CubicArc {
        ends: (from.0.point, to.0.point),
        speeds: (chord, chord),
    }
    .distance_to(p)
}

/// A closing trace's last sample: its start's, in the chart copy nearest
/// where the trace arrives (`arriving`) that its window holds. A start on a
/// seam is reached at the other end of the chart.
pub(super) fn closing_sample(
    start: &MarchSample,
    arriving: &MarchSample,
    windows: [(f64, f64); 4],
    periods: [Option<f64>; 4],
) -> MarchSample {
    let (at, near) = (coordinates(start), coordinates(arriving));
    let copy = |k: usize| {
        let Some(p) = periods[k].filter(|p| p.is_finite() && *p > 0.0) else {
            return at[k];
        };
        let moved = at[k] + ((near[k] - at[k]) / p).round() * p;
        let slack = 1e-12 * p;
        let (lo, hi) = windows[k];
        if moved >= lo - slack && moved <= hi.min(lo + p) + slack {
            moved
        } else {
            at[k]
        }
    };
    MarchSample {
        u1: copy(0),
        v1: copy(1),
        u2: copy(2),
        v2: copy(3),
        point: start.point,
    }
}

/// Estimate a surface normal near a singularity by averaging normals at offset points.
///
/// Samples normals at four offset positions (`±delta` in each parameter direction).
/// Returns the normalised average if at least one offset yields a non-degenerate
/// normal, otherwise returns `None`.
pub(super) fn estimate_normal_near_singularity(
    surface: &SurfaceGeometry,
    u: f64,
    v: f64,
    delta: f64,
) -> Option<Vec3> {
    let offsets = [(delta, 0.0), (-delta, 0.0), (0.0, delta), (0.0, -delta)];
    let mut sum = Vec3::zero();
    let mut count = 0usize;
    for (du, dv) in &offsets {
        let n = surface.normal_at(u + du, v + dv);
        if n.length() > (1e-10 * crate::tuned_scale().powi(2)) {
            sum = sum + n;
            count += 1;
        }
    }
    if count > 0 {
        (sum * (1.0 / count as f64)).normalized()
    } else {
        None
    }
}

/// Build an orthonormal tangent basis in the plane perpendicular to `normal`.
///
/// Returns `(tu, tv)` where `tu` and `tv` are unit vectors perpendicular to
/// `normal` and to each other.
pub(super) fn tangent_basis(normal: &Vec3) -> (Vec3, Vec3) {
    let n = normal.normalized().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    let axis = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let tu = n
        .cross(&axis)
        .normalized()
        .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    let tv = n.cross(&tu);
    (tu, tv)
}

/// Find a march direction at a tangent point using perturbation sampling.
///
/// When `N1 × N2` is near-zero (surfaces are locally tangent), the standard
/// marching direction is undefined.  This function samples 8 directions in the
/// tangent plane of surface 1's normal and picks the one that minimises the
/// distance to `surface2.point_at(u2, v2)` — i.e., the direction that stays
/// closest to the second surface.
///
/// Returns `None` if the normal at `(u1, v1)` is degenerate or all sampled
/// directions are equidistant.
#[allow(clippy::too_many_arguments)]
pub(super) fn find_tangent_march_direction(
    surface1: &SurfaceGeometry,
    u1: f64,
    v1: f64,
    surface2: &SurfaceGeometry,
    u2: f64,
    v2: f64,
    point: &Point3,
    tolerance: &Tolerance,
) -> Option<Vec3> {
    let n1 = surface1.normal_at(u1, v1);
    if n1.length() < (tolerance.numerical_floor() * crate::tuned_scale().powi(2)) {
        return None;
    }
    let delta = tolerance.linear() * 10.0;
    let (tu, tv) = tangent_basis(&n1);

    let mut best_dir = Vec3::zero();
    let mut min_dist = f64::MAX;

    for i in 0..8usize {
        let angle = TAU * i as f64 / 8.0;
        let dir = tu * angle.pcos() + tv * angle.psin();
        let test_point = *point + dir * delta;
        let dist = (test_point - surface2.point_at(u2, v2)).length();
        if dist < min_dist {
            min_dist = dist;
            best_dir = dir;
        }
    }

    best_dir.normalized()
}

/// Wrap a march SEED's periodic coordinates onto the principal
/// branch of each window, by the surface's REAL period (analytic or
/// geometric chart closure — never the window span, which relocates
/// the seed geometrically on a sub-period patch: a grazing
/// strip × cap seed moved by the 0.6-rad window span and the tangent
/// contact vanished in one operand order). A seed expressed on
/// another branch (u = −0.09 on a period-1 closed chart) differs
/// from its first marched neighbour by a full period; the seam
/// splitter reads that as a spurious crossing, the closed-trace
/// rejoin glues the wrong-branch point onto the tail, and the
/// connector piece strands (PK-454: the z = 0.55 band grind served a
/// 24.6% volume lie).
///
/// Past a clamped chart's closure the parameters wrapped to may name another
/// point; the seed's own is then found again on the surface, where it lies
/// on it ([`super::marching_rebranch::named_again`]).
#[allow(clippy::too_many_arguments)]
pub(super) fn principal_branch_seed(
    start: &super::MarchSample,
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    linear: f64,
) -> super::MarchSample {
    let real = |analytic: Option<f64>, chart: Option<f64>| analytic.or(chart);
    let (a1u, a1v) = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface1);
    let (c1u, c1v) = crate::geometry::chart::ChartDescriptor::periods_of(surface1);
    let (a2u, a2v) = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface2);
    let (c2u, c2v) = crate::geometry::chart::ChartDescriptor::periods_of(surface2);
    let wrap = |x: f64, range: (f64, f64), p: Option<f64>| -> f64 {
        match p {
            Some(p) if p.is_finite() && p > 0.0 && x.is_finite() => {
                range.0 + crate::geometry::chart::ops::wrap_into(x - range.0, 0.0, p)
            }
            _ => x,
        }
    };
    let mut s = start.clone();
    s.u1 = wrap(s.u1, u1_range, real(a1u, c1u));
    s.v1 = wrap(s.v1, v1_range, real(a1v, c1v));
    s.u2 = wrap(s.u2, u2_range, real(a2u, c2u));
    s.v2 = wrap(s.v2, v2_range, real(a2v, c2v));
    let named = super::marching_rebranch::named_again;
    (s.u1, s.v1) = named(surface1, (s.u1, s.v1), &start.point, linear);
    (s.u2, s.v2) = named(surface2, (s.u2, s.v2), &start.point, linear);
    s
}

/// Recover a usable surface normal at a singular evaluation during the
/// march (split from `march_one_direction` under the 500-line file
/// budget): try direct estimation near the point, then walk `u`
/// forward with a halving step up to three times. Returns the normal
/// and the possibly reduced step size, or `None` when unrecoverable.
pub(super) fn recover_singular_normal(
    surface: &crate::geometry::surface::SurfaceGeometry,
    u: f64,
    v: f64,
    step_size: f64,
    tolerance: &crate::tolerance::Tolerance,
) -> Option<(crate::geometry::Vec3, f64)> {
    let delta = tolerance.linear() * 10.0;
    if let Some(estimated) = estimate_normal_near_singularity(surface, u, v, delta) {
        return Some((estimated, step_size));
    }
    let mut reduced_step = step_size * 0.5;
    for _attempt in 0..3 {
        if let Some(en) = estimate_normal_near_singularity(surface, u + reduced_step, v, delta) {
            return Some((en, reduced_step));
        }
        reduced_step *= 0.5;
    }
    None
}

/// The cosine between a step's direction and the trace's first step: a
/// trace closing on its start or orbiting it arrives the start's way
/// (positive), one passing it on the far branch of a hairpin the other
/// way (negative). Zero when either step is degenerate.
pub(super) fn arrival_alignment(samples: &[MarchSample], prev: Point3, next: Point3) -> f64 {
    let (Some(first), Some(second)) = (samples.first(), samples.get(1)) else {
        return 0.0;
    };
    let step = next - prev;
    let start = second.point - first.point;
    let lens = step.length() * start.length();
    if lens > 1e-30 {
        step.dot(&start) / lens
    } else {
        0.0
    }
}

/// Whether a trace now at `to`, a step of it passing its start within
/// `within`, has gone round: it stood well past `within` from the start and
/// has crossed the plane across its first step again. The rim of a lens two
/// tolerances deep is under thirteen of its start's `within` round, too short
/// for a test of the trace's length alone.
pub(super) fn has_gone_round(samples: &[MarchSample], to: Point3, within: f64) -> bool {
    let (Some(first), Some(second)) = (samples.first(), samples.get(1)) else {
        return false;
    };
    let start = first.point;
    (to - start).dot(&(second.point - start)) >= 0.0
        && samples
            .iter()
            .any(|s| s.point.distance_to(&start) > 1.5 * within)
}

/// Whether a step of about `step` to `to` lands on the sample before last.
/// Past a tangent point the normals' cross product changes sign, the march
/// steps back, forward and back again, each step whole, and no stall guard
/// counts it: a roller and a free-form plate's march bounced between two
/// points 17,000 times in a minute (SR-V 13049, PK-1402).
pub(super) fn turns_back(samples: &[super::MarchSample], to: Point3, step: f64) -> bool {
    samples.len() >= 2 && samples[samples.len() - 2].point.distance_to(&to) < 0.01 * step
}

/// `samples` less those of a step back within the trace: forward, back and
/// forward again, two turns past a right angle in a row, beside a tangent
/// crossing where the surfaces lie within the tolerance of each other along
/// the curve (two free-form faces, FF-V 9390, whose union and common opened
/// there). One such turn is a curve's own: a thin loop ten steps round turns
/// about at each end (a cylinder touching a cone). The ends stay.
pub(super) fn without_back_steps(mut samples: Vec<MarchSample>) -> Vec<MarchSample> {
    let mut k = 0;
    while k + 3 < samples.len() {
        let [a, b, c, d] = [0, 1, 2, 3].map(|i| samples[k + i].point);
        if (b - a).dot(&(c - b)) >= 0.0 || (c - b).dot(&(d - c)) >= 0.0 {
            k += 1;
            continue;
        }
        // Where the trace goes on past the first turn, the second's place was
        // the step back; where it falls short of it, the first overshot.
        let past = (d - b).dot(&(b - a)) >= 0.0;
        samples.remove(if past { k + 2 } else { k + 1 });
        k = k.saturating_sub(2);
    }
    samples
}

#[cfg(test)]
mod tests {
    use super::super::MarchSample;
    use super::{turns_back, without_back_steps};
    use crate::geometry::Point3;

    #[test]
    fn a_march_back_on_the_sample_before_last_has_turned() {
        let at = |x: f64| MarchSample {
            u1: x,
            v1: 0.0,
            u2: x,
            v2: 0.0,
            point: Point3::new(x, 0.0, 0.0),
        };
        let samples = [at(0.0), at(1e-3)];
        let to = |x: f64| Point3::new(x, 0.0, 0.0);
        assert!(turns_back(&samples, to(1e-12), 1e-3));
        assert!(!turns_back(&samples, to(2e-3), 1e-3));
        // A step shortened, not reversed.
        assert!(!turns_back(&samples, to(1.0001e-3), 1e-3));
        assert!(!turns_back(&samples[..1], to(0.0), 1e-3));
    }
    #[test]
    fn a_step_back_is_dropped_and_a_loops_end_kept() {
        let at = |x: f64, y: f64| MarchSample {
            u1: x,
            v1: y,
            u2: x,
            v2: y,
            point: Point3::new(x, y, 0.0),
        };
        let line = |xs: &[f64]| xs.iter().map(|&x| at(x, 0.0)).collect::<Vec<_>>();
        let xs = |s: &[MarchSample]| s.iter().map(|p| p.point.x).collect::<Vec<_>>();
        let spur = without_back_steps(line(&[0.0, 1.0, 0.9, 2.0, 3.0]));
        assert_eq!(xs(&spur), [0.0, 1.0, 2.0, 3.0]);
        let overshot = without_back_steps(line(&[0.0, 1.0, 0.8, 0.9, 2.0]));
        assert!(xs(&overshot).windows(2).all(|w| w[1] > w[0]));
        // A thin loop turns about once at each end.
        let thin: Vec<MarchSample> = [(0.0, 0.0), (1.0, 0.01), (2.0, 0.0), (1.0, -0.01)]
            .into_iter()
            .chain([(0.0, 0.0), (1.0, 0.01)])
            .map(|(x, y)| at(x, y))
            .collect();
        assert_eq!(without_back_steps(thin.clone()).len(), thin.len());
    }
}
