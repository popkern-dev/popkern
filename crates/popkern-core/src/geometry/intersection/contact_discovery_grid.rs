//! Where a contact search starts: a grid over the first surface's window,
//! seeds where the gap's gradient is locally least and the gap small.

use super::held::HeldStations;
use super::{Gap, ParamWindow, full_periods};
use crate::geometry::intersection::contact_classify::ContactScale;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Grid stations per direction over the first window.
pub(super) const GRID: usize = 24;

/// The grid's steps over `w`, as lengths of parameter.
pub(super) fn steps(w: ParamWindow) -> (f64, f64) {
    let n = GRID as f64;
    ((w.0.1 - w.0.0).abs() / n, (w.1.1 - w.1.0).abs() / n)
}

/// The seeds over `s1`'s window `w1` for its gap from the other surface.
pub(super) fn seeds(
    s1: &SurfaceGeometry,
    gap: &Gap<'_>,
    w1: ParamWindow,
    scale: ContactScale,
) -> Vec<(f64, f64)> {
    let ((u0, u1), (v0, v1)) = w1;
    let (du, dv) = ((u1 - u0) / GRID as f64, (v1 - v0) / GRID as f64);
    let station = |i: usize, j: usize| (u0 + (i as f64 + 0.5) * du, v0 + (j as f64 + 0.5) * dv);
    // The gap on the grid.
    let mut g = vec![None; GRID * GRID];
    let held = HeldStations::of(gap.s2, gap.w2, scale.linear);
    for i in 0..GRID {
        for j in 0..GRID {
            let uv = station(i, j);
            if held.misses(s1, uv, (du, dv)) {
                continue;
            }
            g[i * GRID + j] = gap.at(s1, uv).map(|(x, _)| x);
        }
    }
    // Its discrete gradient's size: central differences, wrapping
    // across a direction that spans its whole period (a cylinder's
    // seam), one-sided at a window's edge (a sphere's pole).
    let (wrap_u, wrap_v) = full_periods(s1, w1);
    let index = |i: isize, j: isize| -> Option<usize> {
        let n = GRID as isize;
        let i = if wrap_u.is_some() { i.rem_euclid(n) } else { i };
        let j = if wrap_v.is_some() { j.rem_euclid(n) } else { j };
        (i >= 0 && j >= 0 && i < n && j < n).then(|| i as usize * GRID + j as usize)
    };
    let point = |k: usize| {
        let (a, b) = station(k / GRID, k % GRID);
        s1.point_at(a, b)
    };
    let mut grad = vec![None; GRID * GRID];
    for i in 0..GRID as isize {
        for j in 0..GRID as isize {
            let k = i as usize * GRID + j as usize;
            let Some(c) = g[k] else {
                continue;
            };
            let p = point(k);
            let diff = |fwd: Option<usize>, back: Option<usize>| -> Option<(f64, f64)> {
                let f = fwd.and_then(|f| g[f].map(|x| (x, point(f))));
                let b = back.and_then(|b| g[b].map(|x| (x, point(b))));
                match (f, b) {
                    (Some((xf, pf)), Some((xb, pb))) => {
                        let h = 0.5 * (pf.distance_to(&pb)).max(1e-300);
                        Some(((xf - xb) / (2.0 * h), h))
                    }
                    (Some((xf, pf)), None) => {
                        let h = pf.distance_to(&p).max(1e-300);
                        Some(((xf - c) / h, h))
                    }
                    (None, Some((xb, pb))) => {
                        let h = pb.distance_to(&p).max(1e-300);
                        Some(((c - xb) / h, h))
                    }
                    (None, None) => None,
                }
            };
            let (Some((gu, hu)), Some((gv, hv))) = (
                diff(index(i + 1, j), index(i - 1, j)),
                diff(index(i, j + 1), index(i, j - 1)),
            ) else {
                continue;
            };
            grad[k] = Some(Slope {
                along: (gu, gv),
                gap: c,
                step: hu.max(hv),
            });
        }
    }
    // Seeds: the gradient locally least among the eight neighbours, and
    // the gap small against the grid's spacing.
    let small = |s: &Slope| s.gap.abs() <= 0.5 * s.step + 10.0 * scale.linear;
    let mut seeds: Vec<(f64, f64)> = Vec::new();
    let mut taken = Vec::new();
    for i in 0..GRID {
        for j in 0..GRID {
            let Some(here) = grad[i * GRID + j].filter(small) else {
                continue;
            };
            let least = (-1isize..=1).all(|a| {
                (-1isize..=1).all(|b| {
                    if (a, b) == (0, 0) {
                        return true;
                    }
                    index(i as isize + a, j as isize + b)
                        .and_then(|k| grad[k])
                        .is_none_or(|o| here.size() <= o.size())
                })
            });
            if least {
                seeds.push(station(i, j));
                taken.push((i as f64 + 0.5, j as f64 + 0.5));
            }
        }
    }
    // And each cell the gradient turns through: a second extremum in the
    // next cell has no least station of its own.
    for i in 0..GRID as isize {
        for j in 0..GRID as isize {
            let corner = |a: isize, b: isize| index(i + a, j + b).and_then(|k| grad[k]);
            let (Some(sw), Some(se), Some(nw), Some(ne)) =
                (corner(0, 0), corner(1, 0), corner(0, 1), corner(1, 1))
            else {
                continue;
            };
            if ![sw, se, nw, ne].iter().any(small) {
                continue;
            }
            let Some((a, b)) = turns_at([sw, se, nw, ne].map(|s| s.along)) else {
                continue;
            };
            let at = (i as f64 + 0.5 + a, j as f64 + 0.5 + b);
            // A seed that near walks to the same place.
            let near = |t: &(f64, f64)| (t.0 - at.0).abs().max((t.1 - at.1).abs()) <= SAME_SEED;
            if !taken.iter().any(near) {
                taken.push(at);
                seeds.push((u0 + at.0 * du, v0 + at.1 * dv));
            }
        }
    }
    seeds
}

/// Grid steps within which two seeds are one.
const SAME_SEED: f64 = 0.35;

/// The gap's slope at a station.
#[derive(Clone, Copy)]
struct Slope {
    /// Per unit length along u and v.
    along: (f64, f64),
    /// The gap there.
    gap: f64,
    /// The grid's step there, in space.
    step: f64,
}

impl Slope {
    fn size(&self) -> f64 {
        (self.along.0 * self.along.0 + self.along.1 * self.along.1).sqrt()
    }
}

/// Where in a cell (each way 0 to 1) the slope read at its corners (south
/// west, south east, north west, north east) vanishes, taken as linear over
/// it; `None` where either part keeps one sign, or the place falls outside.
fn turns_at(corners: [(f64, f64); 4]) -> Option<(f64, f64)> {
    let turns = |part: fn(&(f64, f64)) -> f64| {
        corners.iter().any(|c| part(c) <= 0.0) && corners.iter().any(|c| part(c) >= 0.0)
    };
    if !(turns(|c| c.0) && turns(|c| c.1)) {
        return None;
    }
    let plane = |part: fn(&(f64, f64)) -> f64| {
        let [sw, se, nw, ne] = corners.map(|c| part(&c));
        let (a, b) = (0.5 * (se - sw + ne - nw), 0.5 * (nw - sw + ne - se));
        (0.25 * (sw + se + nw + ne) - 0.5 * (a + b), a, b)
    };
    let ((p, a, b), (q, c, d)) = (plane(|c| c.0), plane(|c| c.1));
    let det = a * d - b * c;
    let (x, y) = ((b * q - d * p) / det, (c * p - a * q) / det);
    let reach = |t: f64| (-0.5..=1.5).contains(&t);
    (reach(x) && reach(y)).then_some((x, y))
}

#[cfg(test)]
#[path = "contact_discovery_grid_tests.rs"]
mod tests;
