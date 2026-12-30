//! The nearest point of a free-form surface: a search from seeds, then the
//! spans that may still hold something nearer.
//!
//! The seeds stand at the middles of the knot spans, and a flat base may be
//! one span from its rim to the pole at its centre. A point of one was
//! walked to the chart's edge and held there, 0.27 off, and read that far
//! from the surface it lay on (corpus CR-V 16184: a curve of the cut passed
//! for the rim between the same two ends, since a curve that far off its
//! faces was allowed as much). A span's control points bound it, so whether
//! another span may hold a nearer point is known, not guessed.
//!
//! Every span is asked, so asking is cheap: a span's points on a lattice are
//! kept with the surface's seeds, laid the first time a point comes near it
//! (a thread's whole wall, laid for the turn a point stood by, took a third of
//! a robot arm's interference check), and a walk starts only from a
//! place nearer than all those about it, which leaves room for a nearer point
//! and is not where the foot already stands. (Seeding and walking every span
//! whose box came near doubled the time of a boolean of free-form bodies.)

use std::cell::OnceCell;

use super::NurbsSurface;
use super::projection_seed_cache::ProjectionSeedField;
use crate::geometry::chart::ChartDescriptor;
use crate::geometry::surface::{SurfaceEval, closest_point_from_seeds};
use crate::geometry::triangle::{Tri, closest_on_triangle};
use crate::geometry::{Point3, Vec3};

/// Lattice points past which the lattice is laid as thinly as it goes.
const MOST_POINTS: usize = 20_000;

/// A place of the lattice as one of its spans has it: the point, and how far
/// the farthest of its neighbours in that span is.
type Place = (Point3, f64);

/// One span of the lattice.
#[derive(Debug, Clone)]
struct Laid {
    /// Its places, both its borders among them, v first.
    places: Vec<Place>,
    /// How far the surface may stand from the triangles between them: a chord
    /// stands off its curve by an eighth of the second difference over it,
    /// along u and along v, and a twisted cell off its two triangles by a
    /// quarter of its twist; twice what they come to together.
    bend: f64,
}

/// The surface's points on a lattice through its spans.
#[derive(Debug)]
pub(super) struct Lattice {
    /// Steps a span is cut into, along u and v.
    steps: (usize, usize),
    /// The stations along u and along v.
    stations: [Vec<f64>; 2],
    /// Each span's own places.
    spans: Vec<OnceCell<Laid>>,
}

impl Lattice {
    /// The lattice over the live spans of `s`, none laid yet; empty where it
    /// has none.
    pub(super) fn of(s: &NurbsSurface) -> Self {
        let live = |knots: &[f64], degree: usize, count: usize| -> Vec<(f64, f64)> {
            let ends = knots.get(degree..=count).unwrap_or_default();
            let spans = ends.windows(2).map(|w| (w[0], w[1]));
            spans.filter(|(a, b)| b > a).collect()
        };
        let spans = [
            live(&s.knots_u, s.degree_u, s.num_u),
            live(&s.knots_v, s.degree_v, s.num_v),
        ];
        let fine = (2 * s.degree_u.max(1), 2 * s.degree_v.max(1));
        let many = spans[0].len() * fine.0 * spans[1].len() * fine.1;
        let steps = if many > MOST_POINTS { (2, 2) } else { fine };
        let along = |spans: &[(f64, f64)], n: usize| -> Vec<f64> {
            let last = spans.last().map(|s| s.1);
            let inside =
                |&(a, b): &(f64, f64)| (0..n).map(move |k| a + (b - a) * k as f64 / n as f64);
            spans.iter().flat_map(inside).chain(last).collect()
        };
        Self {
            steps,
            stations: [along(&spans[0], steps.0), along(&spans[1], steps.1)],
            spans: vec![OnceCell::new(); spans[0].len() * spans[1].len()],
        }
    }

    /// Spans along v.
    fn spans_up(&self) -> usize {
        self.stations[1].len() / self.steps.1
    }

    /// The first place of a span, counted through the whole lattice.
    fn corner(&self, span: usize) -> (usize, usize) {
        let up = self.spans_up();
        (span / up * self.steps.0, span % up * self.steps.1)
    }

    /// The places of a span, laid when first asked for.
    fn span(&self, s: &NurbsSurface, span: usize) -> &Laid {
        self.spans[span].get_or_init(|| {
            let (a, b) = self.corner(span);
            let (m, n) = (self.steps.0 + 1, self.steps.1 + 1);
            let at = (0..m * n).map(|k| (a + k / n, b + k % n));
            let points: Vec<Point3> = at
                .map(|(i, j)| s.point_at(self.stations[0][i], self.stations[1][j]))
                .collect();
            let around = |k: usize| {
                let next = beside_in((k / n, k % n), (m, n));
                let far = next.map(|(i, j)| points[i * n + j].distance_to(&points[k]));
                far.fold(0.0, f64::max)
            };
            let p = |i: usize, j: usize| points[i * n + j] - points[0];
            let along = (1..m - 1).flat_map(|i| (0..n).map(move |j| (i, j)));
            let up = (0..m).flat_map(|i| (1..n - 1).map(move |j| (i, j)));
            let cells = (1..m).flat_map(|i| (1..n).map(move |j| (i, j)));
            let most =
                |all: &mut dyn Iterator<Item = Vec3>| all.map(|d| d.length()).fold(0.0, f64::max);
            let over_u = most(&mut along.map(|(i, j)| p(i - 1, j) - p(i, j) * 2.0 + p(i + 1, j)));
            let over_v = most(&mut up.map(|(i, j)| p(i, j - 1) - p(i, j) * 2.0 + p(i, j + 1)));
            let twist = most(
                &mut cells.map(|(i, j)| p(i - 1, j - 1) - p(i, j - 1) - p(i - 1, j) + p(i, j)),
            );
            let bend = 2.0 * ((over_u + over_v) / 8.0 + twist / 4.0);
            Laid {
                places: (0..points.len()).map(|k| (points[k], around(k))).collect(),
                bend,
            }
        })
    }

    /// The spans `near` names that have the place (`i`, `j`): one on a knot
    /// belongs to those both sides of it.
    fn having<'a>(
        &self,
        near: &'a [bool],
        (i, j): (usize, usize),
    ) -> impl Iterator<Item = usize> + 'a {
        let up = self.spans_up();
        let across = self.stations[0].len() / self.steps.0;
        let steps = self.steps;
        let of = |i: usize, n: usize, count: usize| {
            let (after, on_knot) = (i / n, i.is_multiple_of(n));
            let before = after.checked_sub(1).filter(|_| on_knot);
            before.into_iter().chain((after < count).then_some(after))
        };
        of(i, steps.0, across)
            .flat_map(move |a| of(j, steps.1, up).map(move |b| a * up + b))
            .filter(|&s| near.get(s) == Some(&true))
    }

    /// The point at `at` where a span `near` names has it.
    fn near_point(&self, s: &NurbsSurface, near: &[bool], at: (usize, usize)) -> Option<Point3> {
        let span = self.having(near, at).next()?;
        let (a, b) = self.corner(span);
        let k = (at.0 - a) * (self.steps.1 + 1) + (at.1 - b);
        Some(self.span(s, span).places[k].0)
    }

    /// No part of the surface in the cells about `at`, of the spans `near`
    /// names, is nearer to `point` than this.
    fn clear_by(&self, s: &NurbsSurface, near: &[bool], at: (usize, usize), point: &Point3) -> f64 {
        let (m, n) = self.steps;
        let spans = self.having(near, at).map(|span| {
            let (a, b) = self.corner(span);
            let (i, j) = (at.0 - a, at.1 - b);
            let laid = self.span(s, span);
            let p = |i: usize, j: usize| laid.places[i * (n + 1) + j].0;
            let cells = (i.saturating_sub(1)..(i + 1).min(m))
                .flat_map(|i| (j.saturating_sub(1)..(j + 1).min(n)).map(move |j| (i, j)));
            let off = |t: Tri| closest_on_triangle(point, &t).distance_to(point);
            let least = cells.flat_map(|(i, j)| {
                let (a, b, c, d) = (p(i, j), p(i + 1, j), p(i, j + 1), p(i + 1, j + 1));
                [off([a, b, d]), off([a, d, c])]
            });
            least.fold(f64::INFINITY, f64::min) - laid.bend
        });
        spans.fold(f64::INFINITY, f64::min)
    }
}

/// The places next to (`i`, `j`) in a lattice of `m` by `n`.
fn beside_in(
    (i, j): (usize, usize),
    (m, n): (usize, usize),
) -> impl Iterator<Item = (usize, usize)> {
    (i.saturating_sub(1)..(i + 2).min(m))
        .flat_map(move |a| (j.saturating_sub(1)..(j + 2).min(n)).map(move |b| (a, b)))
        .filter(move |&at| at != (i, j))
}

/// A lattice place a walk may start from.
struct Low {
    /// How far it is from the point asked about.
    away: f64,
    /// How far the farthest of its neighbours is from it.
    around: f64,
    at: (usize, usize),
}

impl NurbsSurface {
    /// `foot`, or a nearer point of a span whose box comes nearer to `point`
    /// than `foot` lies.
    pub(super) fn nearer_in_spans(
        &self,
        point: &Point3,
        foot: (f64, f64),
        field: &ProjectionSeedField,
    ) -> (f64, f64) {
        let off = |(u, v): (f64, f64)| self.point_at(u, v).distance_to(point);
        let size = point.x.abs().max(point.y.abs()).max(point.z.abs());
        // Nearer by less than this is the same point.
        let rounding = 64.0 * f64::EPSILON * size;
        let (mut foot, mut best) = (foot, off(foot));
        if best <= crate::resolution::linear() + rounding {
            return foot;
        }
        let reach = |&(lo, hi): &(Point3, Point3)| {
            let gap = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).max(0.0);
            let (dx, dy, dz) = (
                gap(point.x, lo.x, hi.x),
                gap(point.y, lo.y, hi.y),
                gap(point.z, lo.z, hi.z),
            );
            (dx * dx + dy * dy + dz * dz).sqrt()
        };
        let near: Vec<bool> = field
            .span_boxes
            .iter()
            .map(|b| reach(b) < best - rounding)
            .collect();
        if !near.contains(&true) {
            return foot;
        }
        let lattice = field.lattice.get_or_init(|| Lattice::of(self));
        for low in self.low_places(lattice, &near, point, (foot, best - rounding)) {
            if low.away - low.around >= best - rounding {
                continue;
            }
            if lattice.clear_by(self, &near, low.at, point) >= best - rounding {
                continue;
            }
            let (i, j) = low.at;
            let start = (lattice.stations[0][i], lattice.stations[1][j]);
            if let Some(found) = closest_point_from_seeds(self, point, &[start], (false, false), 1)
                && off(found) < best - rounding
            {
                (foot, best) = (found, off(found));
            }
        }
        foot
    }

    /// The lattice places of the spans `near` names that a walk to a point
    /// nearer than `best` may start from, nearest first, with how far each is:
    /// nearer than those about it, and not beside `foot` unless nearer.
    fn low_places(
        &self,
        lattice: &Lattice,
        near: &[bool],
        point: &Point3,
        (foot, best): ((f64, f64), f64),
    ) -> Vec<Low> {
        let periods = ChartDescriptor::nurbs_evaluation_periods(self);
        let closed = [periods.0.is_some(), periods.1.is_some()];
        let beside = |axis: usize, k: usize, x: f64| {
            let all = &lattice.stations[axis];
            let (first, last) = (all[0], all[all.len() - 1]);
            let before = all[k.saturating_sub(1)];
            let after = all[(k + 1).min(all.len() - 1)];
            let at_seam = closed[axis]
                && ((k == 0 && x >= all[all.len() - 2]) || (k + 1 == all.len() && x <= all[1]));
            at_seam || (before.max(first)..=after.min(last)).contains(&x)
        };
        let whole = (lattice.stations[0].len(), lattice.stations[1].len());
        let mut found: Vec<Low> = Vec::new();
        // How far each place of the span at hand is.
        let mut away: Vec<f64> = Vec::new();
        for span in (0..near.len()).filter(|&s| near[s]) {
            let (a, b) = lattice.corner(span);
            let up = lattice.steps.1 + 1;
            let places = &lattice.span(self, span).places;
            away.clear();
            away.extend(places.iter().map(|(p, _)| p.distance_to(point)));
            for (k, &(_, around)) in places.iter().enumerate() {
                let (at @ (i, j), away_here) = ((a + k / up, b + k % up), away[k]);
                if away_here - around >= best {
                    continue;
                }
                if let Some(low) = found.iter_mut().find(|low| low.at == at) {
                    low.around = low.around.max(around);
                    continue;
                }
                if away_here >= best && beside(0, i, foot.0) && beside(1, j, foot.1) {
                    continue;
                }
                let lower = |(x, y): (usize, usize)| {
                    let own = x.checked_sub(a).zip(y.checked_sub(b));
                    let own = own.filter(|&(x, y)| x <= lattice.steps.0 && y < up);
                    let off = own.map(|(x, y)| away[x * up + y]).or_else(|| {
                        let q = lattice.near_point(self, near, (x, y))?;
                        Some(q.distance_to(point))
                    });
                    off.is_some_and(|off| off < away_here)
                };
                if !beside_in(at, whole).any(lower) {
                    found.push(Low {
                        away: away_here,
                        around,
                        at,
                    });
                }
            }
        }
        found.sort_by(|a, b| a.away.total_cmp(&b.away));
        found
    }
}

#[cfg(test)]
#[path = "nearest_tests.rs"]
mod tests;
