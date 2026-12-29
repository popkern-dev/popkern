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
//! Every span is asked, so asking is cheap: the surface's points on a lattice
//! through its spans are kept with its seeds, and a walk starts only from a
//! place nearer than all those about it, which leaves room for a nearer point
//! and is not where the foot already stands. (Seeding and walking every span
//! whose box came near doubled the time of a boolean of free-form bodies.)

use super::NurbsSurface;
use super::projection_seed_cache::ProjectionSeedField;
use crate::geometry::Point3;
use crate::geometry::chart::ChartDescriptor;
use crate::geometry::surface::{SurfaceEval, closest_point_from_seeds};

/// Lattice points past which the lattice is laid as thinly as it goes.
const MOST_POINTS: usize = 20_000;

/// The surface's points on a lattice through its spans.
#[derive(Debug)]
pub(super) struct Lattice {
    /// Steps a span is cut into, along u and v.
    steps: (usize, usize),
    /// The stations along u and along v.
    stations: [Vec<f64>; 2],
    /// The points, u first, and how far the farthest of its neighbours is
    /// from each.
    points: Vec<(Point3, f64)>,
}

impl Lattice {
    /// The lattice over the live spans of `s`; empty where it has none.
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
        let mut lattice = Self {
            steps,
            stations: [along(&spans[0], steps.0), along(&spans[1], steps.1)],
            points: Vec::new(),
        };
        let [us, vs] = &lattice.stations;
        let at = us.iter().flat_map(|&u| vs.iter().map(move |&v| (u, v)));
        lattice.points = at.map(|(u, v)| (s.point_at(u, v), 0.0)).collect();
        for i in 0..lattice.stations[0].len() {
            for j in 0..lattice.stations[1].len() {
                let (k, p) = (lattice.index(i, j), lattice.point(i, j));
                let far = lattice.about(i, j).map(|(a, b)| lattice.point(a, b));
                lattice.points[k].1 = far.map(|q| q.distance_to(&p)).fold(0.0, f64::max);
            }
        }
        lattice
    }

    fn index(&self, i: usize, j: usize) -> usize {
        i * self.stations[1].len() + j
    }

    fn point(&self, i: usize, j: usize) -> Point3 {
        self.points[self.index(i, j)].0
    }

    /// The lattice places next to (`i`, `j`).
    fn about(&self, i: usize, j: usize) -> impl Iterator<Item = (usize, usize)> {
        let (m, n) = (self.stations[0].len(), self.stations[1].len());
        (i.saturating_sub(1)..(i + 2).min(m))
            .flat_map(move |a| (j.saturating_sub(1)..(j + 2).min(n)).map(move |b| (a, b)))
            .filter(move |&at| at != (i, j))
    }

    /// Whether (`i`, `j`) belongs to a span `near` names.
    fn is_near(&self, near: &[bool], (i, j): (usize, usize)) -> bool {
        let (across, up) = (self.stations[0].len() / self.steps.0, self.spans_up());
        let of = |i: usize, n: usize, count: usize| {
            let (after, on_knot) = (i / n, i.is_multiple_of(n));
            let before = after.checked_sub(1).filter(|_| on_knot);
            before.into_iter().chain((after < count).then_some(after))
        };
        of(i, self.steps.0, across)
            .any(|a| of(j, self.steps.1, up).any(|b| near.get(a * up + b) == Some(&true)))
    }

    /// Spans along v.
    fn spans_up(&self) -> usize {
        self.stations[1].len() / self.steps.1
    }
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
        for (away, i, j) in self.low_places(lattice, &near, point, (foot, best - rounding)) {
            let k = lattice.index(i, j);
            if away - lattice.points[k].1 >= best - rounding {
                continue;
            }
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
    ) -> Vec<(f64, usize, usize)> {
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
        let up = lattice.spans_up();
        let mut low: Vec<(f64, usize, usize)> = Vec::new();
        for span in (0..near.len()).filter(|&s| near[s]) {
            let (a, b) = (span / up * lattice.steps.0, span % up * lattice.steps.1);
            for i in a..=a + lattice.steps.0 {
                for j in b..=b + lattice.steps.1 {
                    let (p, around) = lattice.points[lattice.index(i, j)];
                    let away = p.distance_to(point);
                    if away - around >= best {
                        continue;
                    }
                    let taken = low.iter().any(|&(_, x, y)| (x, y) == (i, j));
                    let known = away >= best && beside(0, i, foot.0) && beside(1, j, foot.1);
                    let lower = |(x, y)| {
                        lattice.point(x, y).distance_to(point) < away
                            && lattice.is_near(near, (x, y))
                    };
                    if !taken && !known && !lattice.about(i, j).any(lower) {
                        low.push((away, i, j));
                    }
                }
            }
        }
        low.sort_by(|a, b| a.0.total_cmp(&b.0));
        low
    }
}

#[cfg(test)]
#[path = "nearest_tests.rs"]
mod tests;
