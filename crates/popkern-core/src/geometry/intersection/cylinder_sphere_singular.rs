//! A cylinder's branch over a sphere where it passes through or beside a
//! pole of the sphere's chart: cut there, sampled closely there, and its
//! longitude at the pole read as a limit.

use std::f64::consts::TAU;

use crate::geometry::{Point3, Vec3};

/// The largest step in sphere-chart longitude the refinement beside a
/// pole leaves (radians): the fit's cubic through coarser steps
/// overshoots the longitude between them, 8e-5 off the ball at points
/// 1e-3 from the axis under quarter-radian steps.
const REFINED_SWEEP: f64 = 0.005;
/// The longitude step of a scan gap (radians) that marks it a pole's
/// sweep, to be refined.
const SINGULAR_SWEEP_GAP: f64 = 0.0625;
/// Bisections of one gap between samples beside a pole.
const MAX_SINGULAR_DEPTH: usize = 48;

/// For each point, its longitude when it lies on a pole of the sphere;
/// `None` elsewhere. At a pole the chart's longitude is `atan2(0, 0)`,
/// arbitrary: a branch ending there (Viviani's curve with the ball's
/// pole at its double point) jumped by it, read as a sweep round the
/// pole and declined to the marcher, which stopped 7.5e-5 short of the
/// point and served pcurves 3.1e-4 off (PK-1139). Approaching a pole
/// along a branch the longitude has a limit, the direction the branch
/// leaves the pole in: `tangent_at` the pole, turned toward the nearest
/// point off it, where the surfaces cross there; that point's own
/// longitude where they are tangent (no tangent across the normals).
/// The neighbour's longitude is a step's turn off the limit, a kink in
/// the pcurve its fit converged to at second order (PK-1169: 1.7e-7 at
/// 16384 samples a turn). "On the pole" is relative to the branch's
/// own motion: within a thousandth of the step to the next sample of
/// the axis (a crossing refined by golden section lies 1e-7 off it,
/// its longitude noise).
pub(super) fn singular_safe_longitudes(
    points: &[Point3],
    near_singular: &dyn Fn(Point3) -> f64,
    chart: impl Fn(Point3, Option<f64>) -> Option<(f64, f64)>,
    tangent_at: impl Fn(Point3) -> Option<Vec3>,
) -> Option<Vec<Option<f64>>> {
    let step = |k: usize| {
        let next = if k + 1 < points.len() {
            k + 1
        } else {
            k.saturating_sub(1)
        };
        points[k].distance_to(&points[next])
    };
    let at_singular: Vec<bool> = (0..points.len())
        .map(|k| near_singular(points[k]) <= 1e-3 * step(k))
        .collect();
    if at_singular.iter().all(|&b| b) {
        return None;
    }
    let mut out = vec![None; points.len()];
    for k in (0..points.len()).filter(|&k| at_singular[k]) {
        let neighbour = (1..points.len()).find_map(|d| {
            [k.checked_sub(d), Some(k + d)]
                .into_iter()
                .flatten()
                .find(|&j| j < points.len() && !at_singular[j])
        })?;
        let toward = points[neighbour] - points[k];
        let along = match tangent_at(points[k]) {
            Some(t) if t.dot(&toward) < 0.0 => points[k] - t * toward.length(),
            Some(t) => points[k] + t * toward.length(),
            None => points[neighbour],
        };
        out[k] = Some(chart(along, None)?.0);
    }
    Some(out)
}

/// The branch's `(θ, t)` samples with more between any two whose
/// sphere longitudes differ by more than `SINGULAR_SWEEP`, while their
/// chord exceeds `floor`: a branch passing beside a pole of the ball
/// sweeps half a turn of longitude over a stretch as short as its
/// distance from the pole, which the scan's uniform θ steps jump, and
/// the scan declined it to the marching path, whose records a rod
/// 3e-4 or less beside a ball's pole failed to assemble (PK-1176).
/// Each sample added at the middle θ takes the ruling root nearer the
/// two it falls between (the branch's own). A sample within `tol` of
/// the pole axis is at the pole, its longitude the pole handling's
/// (`split_at_poles`, `pole_safe_longitudes`): a gap reaching one is
/// not refined.
pub(super) fn refine_singular_sweeps(
    pts: &[(f64, f64)],
    at: &dyn Fn(f64, f64) -> Point3,
    longitude: &dyn Fn(Point3) -> f64,
    root_near: &dyn Fn(f64, f64) -> f64,
    (floor, tol, off_singular): (f64, f64, &dyn Fn(Point3) -> f64),
) -> Vec<(f64, f64)> {
    let step = |x: (f64, f64), y: (f64, f64)| {
        let (p, q) = (at(x.0, x.1), at(y.0, y.1));
        let d = longitude(q) - longitude(p);
        let d = d - TAU * (d / TAU).round();
        let open = p.distance_to(&q) > floor && off_singular(p) > tol && off_singular(q) > tol;
        (d.abs(), open)
    };
    let sweep = |x: (f64, f64), y: (f64, f64)| {
        let (d, open) = step(x, y);
        d > REFINED_SWEEP && open
    };
    let mut out = Vec::with_capacity(pts.len());
    for w in pts.windows(2) {
        out.push(w[0]);
        // Only a gap stepping a pole's sweep (a sixteenth of a radian or
        // more: a loop far from the poles steps a hundredth at 512 a
        // turn) is refined, down to `REFINED_SWEEP`.
        if !matches!(step(w[0], w[1]), (d, true) if d > SINGULAR_SWEEP_GAP) {
            continue;
        }
        // Depth-first bisection of this gap, emitted in order.
        let mut stack = vec![(w[0], w[1], 0usize)];
        let mut pending: Vec<(f64, f64)> = Vec::new();
        while let Some((x, y, depth)) = stack.pop() {
            if depth >= MAX_SINGULAR_DEPTH || !sweep(x, y) {
                pending.push(y);
                continue;
            }
            let theta = 0.5 * (x.0 + y.0);
            let m = (theta, root_near(theta, 0.5 * (x.1 + y.1)));
            stack.push((m, y, depth + 1));
            stack.push((x, m, depth + 1));
        }
        // The gap's end is pushed last of all; the samples before it
        // came in order.
        pending.pop();
        out.extend(pending);
    }
    if let Some(&last) = pts.last() {
        out.push(last);
    }
    out
}

/// The branch `points` (closed when `closed`) cut at each of `poles` it
/// passes through, the pole itself ending both pieces: a branch through
/// a pole of the sphere's chart leaves it at the longitude half a turn
/// from the one it arrived at, a jump no single pcurve makes, and the
/// scan declined it to the marching path as a sweep round the pole,
/// which traced Viviani's curve with the ball's poles on it as nine
/// records, near-duplicate arcs 2e-3 apart and loops at the double
/// point among them (PK-1169). Each piece's end at the pole takes the
/// longitude of its own side (`pole_safe_longitudes`). A branch passes
/// through a pole where the pole lies within a sample step of a chord
/// of the branch; the sample nearest it within a thousandth of the step
/// is replaced, otherwise the pole is put in between.
pub(super) fn split_at_singular_points(
    mut points: Vec<Point3>,
    closed: bool,
    singular: &[Point3],
) -> Vec<(Vec<Point3>, bool)> {
    let mut cuts: Vec<usize> = Vec::new();
    for point in singular {
        let n = points.len();
        if n < 2 {
            break;
        }
        let Some((k, d)) = (0..n - 1)
            .map(|k| {
                let (p, q) = (points[k], points[k + 1]);
                let w = q - p;
                let s = if w.length_squared() > 0.0 {
                    ((*point - p).dot(&w) / w.length_squared()).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (k, point.distance_to(&(p + w * s)))
            })
            .min_by(|x, y| x.1.total_cmp(&y.1))
        else {
            continue;
        };
        let step = points[k].distance_to(&points[k + 1]);
        if d > step {
            continue;
        }
        let at = if points[k].distance_to(point) <= 1e-3 * step {
            points[k] = *point;
            k
        } else if points[k + 1].distance_to(point) <= 1e-3 * step {
            points[k + 1] = *point;
            k + 1
        } else {
            points.insert(k + 1, *point);
            for c in &mut cuts {
                if *c > k {
                    *c += 1;
                }
            }
            k + 1
        };
        cuts.push(at);
    }
    let n = points.len();
    // A cut at an end of an open branch, or at the closing sample of a
    // closed one, cuts nothing.
    cuts.retain(|&c| c > 0 && c + 1 < n);
    cuts.sort_unstable();
    cuts.dedup();
    if cuts.is_empty() {
        return vec![(points, closed)];
    }
    if closed {
        // The closed branch's samples run round once, the last
        // repeating the first: start it at the first cut.
        let first = cuts[0];
        let mut ring: Vec<Point3> = points[first..n - 1].to_vec();
        ring.extend_from_slice(&points[..=first]);
        let shifted: Vec<usize> = cuts.iter().map(|&c| c - first).collect();
        return pieces_between(&ring, &shifted[1..]);
    }
    pieces_between(&points, &cuts)
}

/// The open pieces of `points` between consecutive `cuts` (interior
/// indices, ascending), each cut sample ending one piece and starting
/// the next.
fn pieces_between(points: &[Point3], cuts: &[usize]) -> Vec<(Vec<Point3>, bool)> {
    let mut out = Vec::new();
    let mut start = 0;
    for &c in cuts.iter().chain(std::iter::once(&(points.len() - 1))) {
        if c > start {
            out.push((points[start..=c].to_vec(), false));
        }
        start = c;
    }
    out
}

/// `u` on the branch nearest `prev` (charts are periodic in u).
pub(super) fn unwrap(mut u: f64, prev: Option<f64>) -> f64 {
    if let Some(pu) = prev {
        while u - pu > std::f64::consts::PI {
            u -= TAU;
        }
        while pu - u > std::f64::consts::PI {
            u += TAU;
        }
    }
    u
}
