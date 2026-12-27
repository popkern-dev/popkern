//! Branches joined end to end, and the points along them.
//!
//! A sweep gives its branches as [`Stretch`]es: one root followed between
//! two angles. Where a stretch ends is a numbered place; one that two
//! stretches share is run straight through.

use crate::geometry::Point3;
use popkern_math::PortableMath;
use popkern_math::periodic::{angle_from, angle_near};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// What is where a stretch ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum EndKind {
    /// Nothing: the next stretch goes on.
    Join,
    /// The line or circle only touches: the branch turns back along its
    /// other root.
    Turn,
    /// Two branches cross.
    Cross,
    /// It leaves the window asked for.
    Window,
    /// A tip or a pole of either surface.
    Singular,
}

/// An end of a stretch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct End {
    /// The angle of the line or circle.
    pub theta: f64,
    /// The root there.
    pub root: f64,
    pub kind: EndKind,
    /// The place's number: two ends that join have the same.
    pub place: usize,
}

/// One root followed between two angles.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Stretch {
    /// Which root, as the sweep numbers them.
    pub branch: usize,
    pub from: End,
    pub to: End,
}

/// What a sweep answers about its roots.
pub(super) trait Roots {
    /// The root of `branch` at an angle within a stretch of it.
    fn root(&self, theta: f64, branch: usize) -> f64;
    /// The point of root `t` at `theta`.
    fn point(&self, theta: f64, t: f64) -> Point3;
}

/// One curve: its stretches in order, each with whether it is run backward.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Run {
    pub parts: Vec<(Stretch, bool)>,
    pub closed: bool,
}

/// A point of a run and where the sweep holds it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Station {
    pub theta: f64,
    pub root: f64,
    pub point: Point3,
    /// The part of the run it stands on, and how far along.
    pub at: (usize, f64),
}

/// The two ends of a part in the order it is run.
pub(super) fn ends((stretch, backward): &(Stretch, bool)) -> [End; 2] {
    if *backward {
        [stretch.to, stretch.from]
    } else {
        [stretch.from, stretch.to]
    }
}

fn goes_on(end: &End) -> bool {
    match end.kind {
        EndKind::Join | EndKind::Turn => true,
        EndKind::Cross | EndKind::Window | EndKind::Singular => false,
    }
}

/// `stretches` cut again where one passes a singular place: `places` as
/// the sweep holds them, `(θ, root)`, one within `same` of the root being
/// passed.
pub(super) fn cut_at(
    stretches: Vec<Stretch>,
    places: &[(f64, f64)],
    same: f64,
    roots: &dyn Roots,
    next_place: &mut usize,
) -> Vec<Stretch> {
    let mut out = stretches;
    for &(theta, root) in places {
        let mut cut = Vec::with_capacity(out.len() + 2);
        for s in out {
            let theta = angle_from(theta, s.from.theta);
            let inside = theta > s.from.theta && theta < s.to.theta;
            let here = |t: f64| roots.point(theta, t).distance_to(&roots.point(theta, root));
            if !inside || here(roots.root(theta, s.branch)) > same {
                cut.push(s);
                continue;
            }
            let end = End {
                theta,
                root,
                kind: EndKind::Singular,
                place: *next_place,
            };
            *next_place += 1;
            cut.push(Stretch { to: end, ..s });
            cut.push(Stretch { from: end, ..s });
        }
        out = cut;
    }
    out
}

/// The stretches joined wherever two share a place that is run through.
pub(super) fn joined(stretches: &[Stretch]) -> Vec<Run> {
    let mut left: Vec<Stretch> = stretches.to_vec();
    let mut runs = Vec::new();
    while !left.is_empty() {
        // A run open at an end is begun there; what is left closes.
        let open = |s: &Stretch| !goes_on(&s.from) || !goes_on(&s.to);
        let first = left.remove(left.iter().position(open).unwrap_or(0));
        let mut parts = vec![(first, goes_on(&first.from) && !goes_on(&first.to))];
        let start = ends(&parts[0])[0];
        let mut last = ends(&parts[0])[1];
        while goes_on(&last) {
            let found = left
                .iter()
                .position(|s| s.from.place == last.place || s.to.place == last.place);
            let Some(found) = found else {
                break;
            };
            let next = left.remove(found);
            let part = (next, next.from.place != last.place);
            last = ends(&part)[1];
            parts.push(part);
        }
        let closed = goes_on(&start) && goes_on(&last) && start.place == last.place;
        runs.push(Run { parts, closed });
    }
    runs
}

/// How finely a run is laid out first.
#[derive(Clone, Copy)]
pub(super) struct Fineness {
    /// The widest turn of the curve from one step to the next, in radians.
    pub turn: f64,
    /// The shortest step ever cut in two.
    pub least: f64,
}

/// The first steps a whole turn of the angle is laid out in, and the fewest
/// a stretch is.
const STEPS_A_TURN: f64 = 24.0;
const FEWEST_STEPS: usize = 2;
/// How often a step may be cut in two.
const DEEPEST: usize = 40;

/// What the points of a run are worked out with.
pub(super) struct Layout<'a> {
    pub roots: &'a dyn Roots,
    /// The angles the surfaces' charts show a point at.
    pub angles: &'a dyn Fn(Point3) -> [f64; 3],
}

impl Layout<'_> {
    /// The points along a run, closer where it bends or where a chart turns
    /// fast (beside a pole or a tip).
    pub(super) fn stations(&self, run: &Run, fine: Fineness) -> Vec<Station> {
        let mut out: Vec<Station> = Vec::new();
        for (part, (stretch, _)) in run.parts.iter().enumerate() {
            let at = |x: f64| self.station(run, (part, x));
            let wide = (stretch.to.theta - stretch.from.theta).abs() / TAU;
            let steps = ((wide * STEPS_A_TURN).ceil() as usize).max(FEWEST_STEPS);
            let mut last = at(0.0);
            if out.is_empty() {
                out.push(last);
            }
            for i in 1..=steps {
                let step = |i: usize| i as f64 / steps as f64;
                let next = at(step(i));
                let span = ((step(i - 1), last), (step(i), next));
                self.fill(&at, span, fine, DEEPEST, &mut out);
                last = next;
            }
        }
        out
    }

    /// The point a share `x` of the way along a part. By a turn the roots
    /// part as the square root of the angle left, so the angle is run
    /// slower there, and the points stand evenly.
    pub(super) fn station(&self, run: &Run, (part, along): (usize, f64)) -> Station {
        let (stretch, backward) = &run.parts[part];
        let x = if *backward { 1.0 - along } else { along };
        let (a, b) = (stretch.from, stretch.to);
        let eased = match (a.kind == EndKind::Turn, b.kind == EndKind::Turn) {
            (true, true) => (1.0 - (PI * x).pcos()) / 2.0,
            (true, false) => 1.0 - (FRAC_PI_2 * x).pcos(),
            (false, true) => (FRAC_PI_2 * x).psin(),
            (false, false) => x,
        };
        let (theta, root) = if x <= 0.0 {
            (a.theta, a.root)
        } else if x >= 1.0 {
            (b.theta, b.root)
        } else {
            let theta = a.theta + (b.theta - a.theta) * eased;
            (theta, self.roots.root(theta, stretch.branch))
        };
        Station {
            theta,
            root,
            point: self.roots.point(theta, root),
            at: (part, along),
        }
    }

    /// `stations` with one more in the middle of each step named.
    pub(super) fn closer(&self, run: &Run, stations: &[Station], steps: &[bool]) -> Vec<Station> {
        let mut out = Vec::with_capacity(stations.len() * 2);
        for (pair, &split) in stations.windows(2).zip(steps) {
            out.push(pair[0]);
            if split {
                // Past a join the step begins where the next part does.
                let ((from_part, from), (part, to)) = (pair[0].at, pair[1].at);
                let from = if from_part == part { from } else { 0.0 };
                out.push(self.station(run, (part, 0.5 * (from + to))));
            }
        }
        out.extend(stations.last());
        out
    }

    /// The stations after the first of `span` up to its last.
    fn fill(
        &self,
        at: &dyn Fn(f64) -> Station,
        ((x0, p0), (x1, p1)): ((f64, Station), (f64, Station)),
        fine: Fineness,
        depth: usize,
        out: &mut Vec<Station>,
    ) {
        let x = 0.5 * (x0 + x1);
        let p = at(x);
        let (into, onward) = (p.point - p0.point, p1.point - p.point);
        let long = into.length().max(onward.length()) > fine.least;
        let bends = into.cross(&onward).length().patan2(into.dot(&onward)) > fine.turn;
        // Two halves far from equal hide a bend at either side.
        let uneven = into.length() > 3.0 * onward.length() || onward.length() > 3.0 * into.length();
        let sweeps = || {
            let (a, b) = ((self.angles)(p0.point), (self.angles)(p1.point));
            a.iter()
                .zip(b)
                .any(|(a, b)| (angle_near(b, *a) - a).abs() > 2.0 * fine.turn)
        };
        if depth > 0 && long && (bends || uneven || sweeps()) {
            self.fill(at, ((x0, p0), (x, p)), fine, depth - 1, out);
            self.fill(at, ((x, p), (x1, p1)), fine, depth - 1, out);
        } else {
            out.push(p);
            out.push(p1);
        }
    }
}
