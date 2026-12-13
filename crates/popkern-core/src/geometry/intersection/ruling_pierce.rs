//! The ruling scan shared by the cylinder×quadric pierces: along the
//! cylinder's ruling at angle θ the other surface (a cylinder, a
//! sphere) is met at the roots of a quadratic `a·t² + b·t + c`, its
//! discriminant `D(θ)` deciding the branch structure. Sweeping θ over
//! one period yields every branch by construction: two disjoint loops
//! when `D` stays positive (a full pierce), one loop per positive
//! interval joined at the tangency angles otherwise, and open branches
//! between singular crossings (see `cylinder_cylinder_singular`).

use popkern_math::PortableMath;
use std::f64::consts::TAU;

use super::cylinder_cylinder_singular::{Quad, crossing_branches, stationary_point};
use crate::geometry::Point3;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::surface::SurfaceGeometry;

/// The `(θ, t)` sample sequences of every branch at `density` samples
/// per turn, and whether they are open branches (between crossings)
/// rather than closed loops. `discs` is `D` sampled over one turn;
/// `band` the least peak `D` of a loop (`sub_sample_peaks`), and `miss`
/// the least `−D` of a dip splitting one (`sub_sample_dips`).
pub(super) fn ruling_loops(
    quad: Quad<'_>,
    discs: &[f64],
    a_coef: f64,
    crossings: &[f64],
    density: usize,
    (band, miss): (f64, f64),
) -> (Vec<Vec<(f64, f64)>>, bool) {
    let n = discs.len();
    let all_positive = discs.iter().all(|&d| d > 0.0);
    let root = |theta: f64, low: bool| -> f64 {
        let (disc, b, _) = quad(theta);
        let s = disc.max(0.0).sqrt();
        if low {
            (-b - s) / (2.0 * a_coef)
        } else {
            (-b + s) / (2.0 * a_coef)
        }
    };
    let mut loops: Vec<Vec<(f64, f64)>> = Vec::new();
    let crossing_split = if crossings.is_empty() {
        None
    } else {
        crossing_branches(&quad, discs, crossings, a_coef, density)
    };
    let open_branches = crossing_split.is_some();
    let dips = sub_sample_dips(quad, discs, miss);
    if let Some(branches) = crossing_split {
        loops = branches;
    } else if all_positive && dips.is_empty() {
        // Full pierce: two disjoint closed loops, one per root branch.
        for low in [true, false] {
            let pts: Vec<(f64, f64)> = (0..=density)
                .map(|i| {
                    let theta = i as f64 / density as f64 * TAU;
                    (theta, root(theta, low))
                })
                .collect();
            loops.push(pts);
        }
    } else {
        // Partial pierce: one closed loop per positive-discriminant
        // interval — out along the low root, back along the high
        // root, joined at the tangency angles (disc = 0), refined by
        // bisection.
        let refine = |mut neg: f64, mut pos: f64| -> f64 {
            for _ in 0..60 {
                let mid = 0.5 * (neg + pos);
                if quad(mid).0 > 0.0 {
                    pos = mid;
                } else {
                    neg = mid;
                }
            }
            0.5 * (neg + pos)
        };
        // Find sign-change boundaries walking the scan circularly.
        let mut intervals: Vec<(f64, f64)> = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            if discs[i] <= 0.0 && discs[j] > 0.0 {
                // entering positive: find matching exit
                // The entry bracket's upper end is the NEXT sample's angle,
                // past 2π when it wraps: bracketed [θ_511, 0], the bisection
                // ran across the whole turn and a loop through θ = 0 swept
                // nearly a full turn of negative discriminants (two cylinders
                // overlapping 1e-5 at a touch on θ = 0, fitted 160 long).
                let theta_in = refine(i as f64 / n as f64 * TAU, (i + 1) as f64 / n as f64 * TAU);
                let mut k = j;
                while discs[(k + 1) % n] > 0.0 {
                    k = (k + 1) % n;
                    if k == i {
                        break;
                    }
                }
                // The exit bracket [last positive, first non-positive]
                // unwrapped TOGETHER past θ_in: an interval running
                // through θ = 0 bracketed [26°, 385°] when each end
                // was unwrapped on its own, and the loop ran the full
                // turn through negative discriminants (PK-782: 9.53
                // off the second cylinder, densified to 32770 points).
                let mut exit_pos = k as f64 / n as f64 * TAU;
                if exit_pos < theta_in {
                    exit_pos += TAU;
                }
                let theta_out = refine(exit_pos + TAU / n as f64, exit_pos);
                let theta_out = if theta_out > theta_in {
                    theta_out
                } else {
                    theta_out + TAU
                };
                intervals.push((theta_in, theta_out));
            }
        }
        // A positive interval narrower than the scan step leaves no
        // positive sample: its peak, refined, brackets it.
        let step = TAU / n as f64;
        for peak in sub_sample_peaks(quad, discs, band) {
            intervals.push((refine(peak - step, peak), refine(peak + step, peak)));
        }
        // A negative dip narrower than the step splits the positive
        // stretch holding it: each side turns at its own zero.
        let dip_sides: Vec<(f64, f64)> = dips
            .iter()
            .filter_map(|&d| {
                let side = |dir: f64| {
                    let mut h = step / 64.0;
                    while quad(d + dir * h).0 <= 0.0 {
                        h *= 2.0;
                        if h > 2.0 * step {
                            return None;
                        }
                    }
                    Some(refine(d, d + dir * h))
                };
                Some((side(-1.0)?, side(1.0)?))
            })
            .collect();
        let intervals = if all_positive {
            circle_less_dips(&dip_sides)
        } else {
            split_at_dips(intervals, &dip_sides)
        };
        for (theta_in, theta_out) in intervals {
            let span = theta_out - theta_in;
            // At least 16 per side at the base density, doubling with it:
            // a thin loop (two cylinders overlapping 1e-5 at a touch,
            // 4e-3 rad of θ) kept 16 at every density, and the fit
            // never converged.
            let floor = 16 * (density / n.max(1)).max(1);
            let m = ((span / TAU * density as f64).ceil() as usize).max(floor);
            // Cosine spacing: at the tangency ends the roots move as
            // √(θ − θ_end), which no uniform θ sampling fits — a
            // 50° loop of two r5 cylinders densified to the cap,
            // 32770 points (PK-782). In φ, with θ the cosine map,
            // √disc ∝ sin φ and the loop is smooth.
            let at = |i: usize| {
                let phi = std::f64::consts::PI * i as f64 / m as f64;
                theta_in + span * 0.5 * (1.0 - phi.pcos())
            };
            // The turning rulings touch: their one root is the double root,
            // both ways. Read as −b ± √D there, the rounding of D (1e-10 on
            // a ball and a rod a metre across) stood the loop's first and
            // last points 2.6e-5 apart, an open record no face held, and a
            // ball ten tolerances through the rod's wall was served as
            // inside it (generated corpus YS-I 3910, PK-1398).
            let root = |i: usize, low: bool| {
                let theta = at(i);
                if i == 0 || i == m {
                    -quad(theta).1 / (2.0 * a_coef)
                } else {
                    root(theta, low)
                }
            };
            let mut pts: Vec<(f64, f64)> = Vec::with_capacity(2 * m + 2);
            for i in 0..=m {
                pts.push((at(i), root(i, true)));
            }
            // Back along the high root from before the far tangency
            // point (the low root's last sample already stands there: a
            // repeated sample is a zero chord, and the fit through it rang
            // out to 2 units round a loop 0.1 long).
            for i in (0..m).rev() {
                pts.push((at(i), root(i, false)));
            }
            // Close back to the start point (same tangency point).
            loops.push(pts);
        }
    }
    (loops, open_branches)
}

/// The peaks of `D` the scan `discs` sampled only below zero: each local
/// maximum of the samples at or under zero refined to the root of `D′`
/// (`stationary_point`), kept where `D` reaches `band`, the roots there
/// more than the tolerance apart (`(a·tol)²`, as for a crossing): a
/// loop narrower is a touch (an exact internal touch of a ball and a
/// cylinder peaked at a rounding-sized positive `D`). Two cylinders
/// overlapping by 1e-5 at a touch meet in a loop 9e-3 rad wide in θ,
/// narrower than the 512-sample scan's step, and the arm answered "no
/// intersection" (W3 near-miss cells).
pub(super) fn sub_sample_peaks(quad: Quad<'_>, discs: &[f64], band: f64) -> Vec<f64> {
    let n = discs.len();
    let step = TAU / n as f64;
    (0..n)
        .filter(|&i| {
            let (prev, next) = (discs[(i + n - 1) % n], discs[(i + 1) % n]);
            discs[i] <= 0.0 && discs[i] >= prev && discs[i] > next
        })
        .filter_map(|i| {
            let peak = refine_peak(quad, i as f64 * step, step);
            (quad(peak).0 >= band.max(f64::MIN_POSITIVE)).then_some(peak)
        })
        .collect()
}

/// The dips of `D` the scan `discs` sampled only above zero, mirroring
/// `sub_sample_peaks`: each local minimum of the positive samples refined
/// to the root of `D′`, kept where `D` falls to `−miss`: the ruling there
/// passes the other surface by more than the tolerance
/// (`cylinder_cylinder_singular::reach_band`). Two equal cylinders with crossing axes shifted
/// 2e-6 apart have no roots over a dip 4e-3 rad wide, and the scan read a
/// full pierce: two root loops touching at the dip. A dip within the
/// tolerance is no split: a cylinder and a sphere crossing tangentially
/// with the pinch opened half a tolerance, split there by the crossing
/// band (`(a·ε)²`, a gap of `ε² / 8R`), were served two loops passing
/// within the tolerance and their differences a body.
pub(super) fn sub_sample_dips(quad: Quad<'_>, discs: &[f64], miss: f64) -> Vec<f64> {
    let n = discs.len();
    let step = TAU / n as f64;
    (0..n)
        .filter(|&i| {
            let (prev, next) = (discs[(i + n - 1) % n], discs[(i + 1) % n]);
            discs[i] > 0.0 && discs[i] <= prev && discs[i] < next
        })
        .filter_map(|i| {
            let dip = refine_extremum(&|t| -quad(t).0, quad, i as f64 * step, step);
            (quad(dip).0 <= -miss.max(f64::MIN_POSITIVE)).then_some(dip)
        })
        .collect()
}

/// The positive stretches of a turn whose samples are all positive, less
/// the dips with zeros `sides` (`(left, right)` each): one from each dip's
/// right zero to the next dip's left.
fn circle_less_dips(sides: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut sorted = sides.to_vec();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    (0..sorted.len())
        .map(|k| {
            let from = sorted[k].1;
            let mut to = sorted[(k + 1) % sorted.len()].0;
            while to <= from {
                to += TAU;
            }
            (from, to)
        })
        .collect()
}

/// `intervals` with each split at the dips (zeros `sides`) lying inside it.
fn split_at_dips(intervals: Vec<(f64, f64)>, sides: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for (lo, hi) in intervals {
        let mut inside: Vec<(f64, f64)> = sides
            .iter()
            .filter_map(|&(l, r)| {
                let shift = ((lo - l) / TAU).ceil() * TAU;
                let (l, r) = (l + shift, r + shift + if r < l { TAU } else { 0.0 });
                (l > lo && r < hi).then_some((l, r))
            })
            .collect();
        inside.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut from = lo;
        for (l, r) in inside {
            out.push((from, l));
            from = r;
        }
        out.push((from, hi));
    }
    out
}

/// The maximum of `D` within a step of `theta`: golden section on its
/// values, then the root of `D′` beside it (`stationary_point`: a flat
/// peak located by its values alone is off by `√(δ / D″)`).
fn refine_peak(quad: Quad<'_>, theta: f64, step: f64) -> f64 {
    refine_extremum(&|t| quad(t).0, quad, theta, step)
}

/// The maximum of `f` (`±D`) within a step of `theta`: golden section,
/// then the root of `D′` beside it.
fn refine_extremum(f: &dyn Fn(f64) -> f64, quad: Quad<'_>, theta: f64, step: f64) -> f64 {
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (a, b) = (theta - step, theta + step);
    let (mut lo, mut hi) = (a, b);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..80 {
        if f1 >= f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - g * (hi - lo);
            f1 = f(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + g * (hi - lo);
            f2 = f(x2);
        }
    }
    stationary_point(quad, (a, b), 0.5 * (lo + hi))
}

/// The largest distance from `curve` (sampled at four points per fit
/// sample) to either surface, measured on the implicit surfaces
/// (cylinders and spheres; any other surface reads 0), and of either
/// pcurve's image from it.
pub(super) fn fit_deviation(
    curve: &CurveOnSurface,
    surface1: &SurfaceGeometry,
    surface2: &SurfaceGeometry,
    samples: usize,
) -> f64 {
    use crate::geometry::curve::CurveEval;
    use crate::geometry::surface::SurfaceEval;
    let off = |surface: &SurfaceGeometry, p: Point3| -> f64 {
        match surface {
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let Some(a) = axis.normalized() else {
                    return 0.0;
                };
                let rel = p - *origin;
                ((rel - a * rel.dot(&a)).length() - radius).abs()
            }
            SurfaceGeometry::Sphere { center, radius, .. } => {
                (p.distance_to(center) - radius).abs()
            }
            _ => 0.0,
        }
    };
    // The pcurves' images too (the fit gives the 3D curve and both
    // pcurves one parameter): near a sphere's pole a loop's chart u
    // turns fast while θ steps evenly, and a fit densified on the 3D
    // curve alone left its sphere pcurve far off, the boolean keeping
    // the wrong side of it.
    let image_off =
        |pcurve: &crate::geometry::NurbsCurve, surface: &SurfaceGeometry, t: f64, p: Point3| {
            let (s0, s1) = pcurve.parameter_range();
            let (c0, c1) = curve.curve_3d.parameter_range();
            let s = s0 + (s1 - s0) * (t - c0) / (c1 - c0);
            let q = pcurve.point_at(s);
            surface.point_at(q.x, q.y).distance_to(&p)
        };
    let (t0, t1) = curve.curve_3d.parameter_range();
    let k = 4 * samples.max(1);
    (0..=k)
        .map(|i| {
            let t = t0 + (t1 - t0) * i as f64 / k as f64;
            let p = curve.curve_3d.point_at(t);
            off(surface1, p)
                .max(off(surface2, p))
                .max(image_off(&curve.curve_uv1, surface1, t, p))
                .max(image_off(&curve.curve_uv2, surface2, t, p))
        })
        .fold(0.0, f64::max)
}
