//! Fit-ladder pins for [`fit_march_samples`] (PK-673).

use super::fit_march_samples;
use crate::geometry::Point3;
use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_account::EDGE_TO_EDGE;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::SurfaceGeometry;

/// A surface to name: the fit is of the samples alone.
fn floor() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

const RADIUS: f64 = 1.229_367_061_317_363;
const PITCH: f64 = 0.5;
/// Axial ripple on the helix: amplitude and waves per turn. Enough
/// detail that the 1/5 and 2/5 least-squares rungs miss the residual
/// target and the ladder climbs, as it does on built thread walls.
const RIPPLE: f64 = 2.0e-4;
const WAVES: f64 = 24.0;

/// The rippled helix at angle `theta`.
fn curve_at(theta: f64) -> Point3 {
    Point3::new(
        RADIUS * theta.cos(),
        RADIUS * theta.sin(),
        PITCH * theta / std::f64::consts::TAU + RIPPLE * (WAVES * theta).sin(),
    )
}

/// Distance from `q` to the rippled helix near angle `hint` (dense
/// bracket, then golden-free ternary refinement; the curve is smooth
/// and the hint is within a sample interval).
fn curve_distance(q: &Point3, hint: f64) -> f64 {
    let mut best = (f64::MAX, hint);
    for k in -200..=200 {
        let t = hint + k as f64 * 1.0e-4;
        let d = curve_at(t).distance_to(q);
        if d < best.0 {
            best = (d, t);
        }
    }
    let (mut lo, mut hi) = (best.1 - 1.0e-4, best.1 + 1.0e-4);
    for _ in 0..80 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        if curve_at(m1).distance_to(q) < curve_at(m2).distance_to(q) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    curve_at(0.5 * (lo + hi)).distance_to(q)
}

/// One turn of exact samples at the radial arm's density (256 per
/// wrap), the first interval cut short by a seam crossing the way the
/// radial level-curve splitter emits them. The fitted curve must stay
/// on the sampled curve BETWEEN samples, not only at them: the
/// least-squares rung at 4/5 of the sample count meets the residual
/// target at every sample yet rings inside the clamped end spans
/// (PK-673: 1.0e-4 off the flank in the first interval of the nut's
/// crest × flank records); the ladder now interpolates past half the
/// sample count.
#[test]
fn exact_samples_fit_without_end_ringing() {
    let step = std::f64::consts::TAU / 256.0;
    let mut thetas = vec![0.0, 0.45 * step];
    let mut t = 0.45 * step;
    while t + step < std::f64::consts::TAU {
        t += step;
        thetas.push(t);
    }
    thetas.push(std::f64::consts::TAU);
    let samples: Vec<MarchSample> = thetas
        .iter()
        .map(|&th| MarchSample {
            u1: th,
            v1: 0.0,
            u2: th,
            v2: 0.0,
            point: curve_at(th),
        })
        .collect();
    let fit =
        fit_march_samples((&floor(), &floor()), &samples, (false, EDGE_TO_EDGE)).expect("fit");
    let mut params = vec![0.0];
    let mut total = 0.0;
    for w in samples.windows(2) {
        total += w[0].point.distance_to(&w[1].point);
        params.push(total);
    }
    let mut worst = 0.0_f64;
    for i in 0..samples.len() - 1 {
        for f in [0.25, 0.5, 0.75] {
            let tm = (params[i] + f * (params[i + 1] - params[i])) / total;
            let q = fit.curve_3d.point_at(tm);
            let hint = thetas[i] + f * (thetas[i + 1] - thetas[i]);
            worst = worst.max(curve_distance(&q, hint));
        }
    }
    assert!(
        worst < 1.0e-6,
        "fit ({} control points) strays {worst:.3e} from the sampled curve between samples",
        fit.curve_3d.control_points.len()
    );
}

/// A march creeping in beside a chart's singular point repeats a
/// sample exactly (a step whose Newton returned the previous point):
/// a rippled run whose least-squares rungs miss the residual target,
/// so the ladder climbs to interpolation, with one sample doubled near
/// its end. The doubled sample takes the same chord-length parameter
/// and the interpolating system is singular; the run must fit, through
/// every sample, rather than be dropped (measured: a plane × cone
/// parabola passing 5e-6 from the apex lost one arm, PK-1292).
#[test]
fn a_repeated_march_sample_does_not_decline_the_fit() {
    let mut samples: Vec<MarchSample> = (0..1500)
        .map(|i| {
            let x = i as f64 * 1.0e-3;
            MarchSample {
                u1: x,
                v1: 0.0,
                u2: x,
                v2: 0.0,
                point: Point3::new(x, RIPPLE * (WAVES * 40.0 * x).sin(), 0.0),
            }
        })
        .collect();
    let repeated = samples[1495].clone();
    samples.insert(1496, repeated);
    let fit = fit_march_samples((&floor(), &floor()), &samples, (false, EDGE_TO_EDGE))
        .expect("the run is fitted");
    let (lo, hi) = fit.curve_3d.parameter_range();
    let total: f64 = samples
        .windows(2)
        .map(|w| w[0].point.distance_to(&w[1].point))
        .sum();
    let mut acc = 0.0;
    let mut worst = 0.0_f64;
    for (i, s) in samples.iter().enumerate() {
        if i > 0 {
            acc += s.point.distance_to(&samples[i - 1].point);
        }
        let t = lo + (hi - lo) * acc / total;
        worst = worst.max(fit.curve_3d.point_at(t).distance_to(&s.point));
    }
    assert!(worst < 1.0e-9, "worst sample residual {worst:.3e}");
}

/// A closed march on a circle whose second chart's angle crosses its
/// seam inside the closure gap: the samples run from angle 0.1 round to
/// 0.1 short of a turn, `u2` the angle advanced by 0.05 and wrapped into
/// one period: its seam lies at 0.05 short of a turn, inside the gap, so
/// the last sample sits just under it and the first just past it.
fn closed_march_across_a_seam(n: usize, tail_duplicate: bool) -> Vec<MarchSample> {
    use std::f64::consts::TAU;
    let at = |t: f64| MarchSample {
        point: Point3::new(t.cos(), t.sin(), 0.0),
        u1: t,
        v1: 0.0,
        u2: (t + 0.05).rem_euclid(TAU),
        v2: 0.0,
    };
    let mut out: Vec<MarchSample> = (0..n)
        .map(|k| at(0.1 + (TAU - 0.2) * k as f64 / (n - 1) as f64))
        .collect();
    if tail_duplicate {
        out.push(at(0.1 + 1e-6));
    }
    out
}

#[test]
fn closing_a_march_repeats_its_first_sample_parameters_and_all() {
    let samples = closed_march_across_a_seam(40, false);
    let closed = super::close_marched_loop(&samples);
    assert_eq!(closed.len(), samples.len() + 1);
    let (first, last) = (&closed[0], &closed[closed.len() - 1]);
    assert_eq!(
        (last.point, last.u1, last.u2),
        (first.point, first.u1, first.u2)
    );
    // The closing step jumps the second chart's seam: a splitter sees it.
    let before = &closed[closed.len() - 2];
    assert!((last.u2 - before.u2).abs() > std::f64::consts::PI);
    // The weld keeps the tail's parameters where they do not close, so
    // its closing step shows no jump to split.
    let welded = super::weld_closed_loop(&samples);
    let (wb, wl) = (&welded[welded.len() - 2], &welded[welded.len() - 1]);
    assert!((wl.u2 - wb.u2).abs() < std::f64::consts::PI);
}

#[test]
fn closing_a_march_drops_a_tail_sample_on_its_start() {
    let samples = closed_march_across_a_seam(40, true);
    let closed = super::close_marched_loop(&samples);
    assert_eq!(closed.len(), samples.len());
    assert_eq!(closed[closed.len() - 1].point, closed[0].point);
}
