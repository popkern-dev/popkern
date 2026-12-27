//! Whether two surfaces are one place over the area two faces cover: the
//! one test of it (`docs/architecture/same-place.md`).
//!
//! "The same surface" is the wrong question. Two balls whose radii differ
//! by a micron are two surfaces, but over a face a tenth of a millimetre
//! wide nothing tells them apart; two planes can meet at one corner of a
//! face and stand a millimetre apart at the other. So the answer
//! ([`Lie`]) is about an area: where both faces' boxes reach.
//!
//! How it is found, best first ([`SamePlaceRung`]):
//!
//! 1. **Numbers.** Two simple surfaces of one kind: the differences of
//!    their centres, axes, radii and angles bound the gap over the ball
//!    round the area ([`numbers`]).
//! 2. **Bound.** A spline surface put into the other's equation is a
//!    polynomial, which its control values bound; two spline surfaces on
//!    one chart are compared by their nets ([`spline`]).
//! 3. **Measured.** Points of each on the other. One point farther than
//!    the reach settles that they are not the same. All within says that
//!    they are, as a measurement ([`Placed::found`]).
//!
//! Two faces that only cross, touch or share an edge are within the reach of
//! each other there too. So one place takes an area: the two must still be
//! one a little beside ([`BESIDE`]).

mod numbers;
mod spline;
mod without_faces;

pub use without_faces::carries_both;
pub(crate) use without_faces::windows_are_one;

use super::analytic_surfaces::orthonormal_basis;
use super::intersection::surface_subdivision::Aabb;
use super::surface::{SurfaceEval, SurfaceGeometry};
use super::{Point3, Vec3};
use crate::attempt::Climb;

crate::ladder! {
    /// How two surfaces are found to be one place.
    pub enum SamePlaceRung: "same place", equal {
        /// The differences of two simple surfaces' numbers.
        Numbers => "from the numbers",
        /// A bound on a spline surface's gap.
        Bound => "from a bound",
        /// Points of each measured to the other.
        Measured => "by measuring",
    }
}

/// Stations a side of an area is measured at, each way of its chart.
const STATIONS: usize = 4;
/// And where the shared area holds none of those.
const FINE_STATIONS: usize = 13;
/// How far beside a point its neighbours stand, in parts of the face.
const BESIDE: f64 = 1.0 / 64.0;
/// A chart whose steps one way are this much shorter than the other is
/// pinched there.
const PINCHED: f64 = 1e-2;

/// How two surfaces lie over the area both faces cover.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Lie {
    /// Within the reach of each other all over.
    Same {
        /// The widest gap: a bound where one was found, else the widest
        /// measured.
        widest: f64,
    },
    /// Farther apart than the reach.
    Apart {
        /// A point of one of them.
        at: Point3,
        /// Its distance from the other.
        gap: f64,
    },
    /// One place over part of the area and apart over the rest: two
    /// spline surfaces that share a stretch and then part.
    OverPart {
        /// A point where they are one.
        within: Point3,
        /// A point where they are not.
        beyond: Point3,
    },
    /// The faces cover no area together: they are clear of each other, or
    /// meet along a curve or at a point.
    NothingShared,
}

/// How two surfaces lie, and how that was found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placed {
    /// The answer.
    pub lie: Lie,
    /// The rung that gave it.
    pub found: SamePlaceRung,
}

impl Placed {
    /// The widest gap between the two, where they are one place.
    pub fn same(&self) -> Option<f64> {
        match self.lie {
            Lie::Same { widest } => Some(widest),
            Lie::Apart { .. } | Lie::OverPart { .. } | Lie::NothingShared => None,
        }
    }
}

/// Part of a surface's chart: its range of `u` and of `v`.
pub type Window = ((f64, f64), (f64, f64));

/// A face's part of a surface.
pub struct Area<'a> {
    /// The surface.
    pub surface: &'a SurfaceGeometry,
    /// The window of its chart the face lies in.
    pub window: Window,
    /// A box round the face.
    pub reach_box: Aabb,
    /// Points of the face's boundary.
    pub boundary: Vec<Point3>,
    /// Whether the face covers a point of the chart. Asked only where some
    /// points say one place and others do not.
    pub covers: &'a dyn Fn((f64, f64)) -> bool,
}

/// Where the question is asked, and how.
struct Over {
    /// The area.
    within: Aabb,
    /// Whether one place in part is to be told from apart: otherwise the
    /// first point past the reach is the answer.
    parts: bool,
    /// Whether each surface must reach all of it: a point one of them ends
    /// short of is then apart, and otherwise says nothing.
    whole: bool,
    /// Whether the areas are windows alone, with no face in them: a spline
    /// surface then ends where its window does, and windows sharing less
    /// than a station of either are taken to share nothing.
    windows: bool,
    reach: f64,
}

/// How `a` and `b` lie where both faces are: within `reach` of each other,
/// or not.
pub fn surfaces_lie(a: &Area<'_>, b: &Area<'_>, reach: f64) -> Placed {
    match shared_box(&a.reach_box, &b.reach_box, reach) {
        Some(within) => ask(
            a,
            b,
            &Over {
                within,
                parts: true,
                whole: false,
                windows: false,
                reach,
            },
        ),
        None => Placed {
            lie: Lie::NothingShared,
            found: SamePlaceRung::Numbers,
        },
    }
}

/// How `a` and `b` lie over both faces' whole extent: whether one surface
/// carries the two, which a merge of faces side by side asks.
pub fn one_surface(a: &Area<'_>, b: &Area<'_>, reach: f64) -> Placed {
    let least = |x: f64, y: f64| x.min(y) - reach;
    let most = |x: f64, y: f64| x.max(y) + reach;
    let (p, q) = (&a.reach_box, &b.reach_box);
    let within = Aabb {
        min: Point3::new(
            least(p.min.x, q.min.x),
            least(p.min.y, q.min.y),
            least(p.min.z, q.min.z),
        ),
        max: Point3::new(
            most(p.max.x, q.max.x),
            most(p.max.y, q.max.y),
            most(p.max.z, q.max.z),
        ),
    };
    ask(
        a,
        b,
        &Over {
            within,
            parts: false,
            whole: true,
            windows: false,
            reach,
        },
    )
}

fn ask(a: &Area<'_>, b: &Area<'_>, over: &Over) -> Placed {
    let reach = over.reach;
    let (centre, radius) = ball_round(&over.within, a, b);
    let mut climb = Climb::new(&SamePlaceRung::ALL);
    let mut measured = None;
    while let Some(rung) = climb.next_rung() {
        let lie = match rung {
            SamePlaceRung::Numbers => numbers::gap(a.surface, b.surface, centre, radius)
                .filter(|gap| *gap <= reach)
                .map(|widest| Lie::Same { widest }),
            SamePlaceRung::Bound => {
                // A bound is worth its price only for surfaces whose points
                // are already within the reach.
                let seen = *measured.insert(measure(a, b, over));
                match seen {
                    Lie::Same { .. } => {
                        spline::gap(a, b, &over.within, reach).map(|widest| Lie::Same { widest })
                    }
                    Lie::Apart { .. } | Lie::OverPart { .. } | Lie::NothingShared => None,
                }
            }
            SamePlaceRung::Measured => Some(measured.take().unwrap_or_else(|| measure(a, b, over))),
        };
        match lie {
            Some(lie) => {
                climb.served();
                return Placed { lie, found: rung };
            }
            None => climb.skipped("no bound within the reach"),
        }
    }
    Placed {
        lie: measure(a, b, over),
        found: SamePlaceRung::Measured,
    }
}

/// The ball round the area asked about.
fn ball_round(within: &Aabb, a: &Area<'_>, b: &Area<'_>) -> (Point3, f64) {
    let centre = within.min + (within.max - within.min) * 0.5;
    // Faces meeting at a corner alone share next to nothing: asked over no
    // more than that, any two planes through it would be one place.
    let least = BESIDE * least_diagonal(a, b);
    (centre, (0.5 * within.diagonal()).max(least))
}

/// Where the two boxes meet, each widened by the reach twice over: a point a
/// little past the reach from the other surface is still asked about.
fn shared_box(a: &Aabb, b: &Aabb, reach: f64) -> Option<Aabb> {
    let pad = 2.0 * reach;
    let min = Point3::new(
        a.min.x.max(b.min.x) - pad,
        a.min.y.max(b.min.y) - pad,
        a.min.z.max(b.min.z) - pad,
    );
    let max = Point3::new(
        a.max.x.min(b.max.x) + pad,
        a.max.y.min(b.max.y) + pad,
        a.max.z.min(b.max.z) + pad,
    );
    (min.x <= max.x && min.y <= max.y && min.z <= max.z).then_some(Aabb { min, max })
}

fn holds(b: &Aabb, p: &Point3) -> bool {
    let within = |x: f64, lo: f64, hi: f64| lo <= x && x <= hi;
    within(p.x, b.min.x, b.max.x) && within(p.y, b.min.y, b.max.y) && within(p.z, b.min.z, b.max.z)
}

/// A point of one surface read against the other.
struct Reading {
    at: Point3,
    gap: f64,
    /// Whether the first of the pair is the surface the point is of.
    of_a: bool,
    uv: Option<(f64, f64)>,
    foot: (f64, f64),
}

/// Where a point lies from a surface.
enum Read {
    /// Over it: the distance and the foot.
    Over { gap: f64, foot: (f64, f64) },
    /// Past the end of a bounded surface.
    Past { gap: f64 },
    /// It has no foot there.
    Nowhere,
}

/// How `p` lies from `other`.
fn read(p: &Point3, other: &Area<'_>, over: &Over) -> Read {
    let reach = over.reach;
    let Some(foot) = other.surface.closest_point(p) else {
        return Read::Nowhere;
    };
    let (u, v) = foot;
    let across = *p - other.surface.point_at(u, v);
    let gap = across.length();
    if over.windows && other.surface.is_free_form() && !in_window(foot, other.window) {
        return Read::Past { gap };
    }
    if gap > reach && other.surface.is_free_form() {
        let past = |along: Vec3| {
            along
                .normalized()
                .is_some_and(|d| 2.0 * across.dot(&d).abs() > gap)
        };
        if past(other.surface.partial_u(u, v)) || past(other.surface.partial_v(u, v)) {
            return Read::Past { gap };
        }
    }
    Read::Over { gap, foot }
}

/// Whether a foot lies in a window, rounding allowed.
fn in_window((u, v): (f64, f64), ((u0, u1), (v0, v1)): Window) -> bool {
    let inside = |x: f64, lo: f64, hi: f64| {
        let slack = 1e-9 * (hi - lo);
        lo - slack <= x && x <= hi + slack
    };
    inside(u, u0, u1) && inside(v, v0, v1)
}

/// How the two lie at points of both.
fn measure(a: &Area<'_>, b: &Area<'_>, over: &Over) -> Lie {
    let reach = over.reach;
    // Two simple surfaces that part anywhere in the area share only a
    // crossing or a touch: one point apart is the answer.
    let simple = !a.surface.is_free_form() && !b.surface.is_free_form();
    let mut readings = Vec::new();
    for stations in [STATIONS, FINE_STATIONS] {
        for (of_a, x, y) in [(true, a, b), (false, b, a)] {
            let edge = x.boundary.iter().map(|p| (None, *p));
            for (uv, at) in grid(x, stations).chain(edge) {
                if !holds(&over.within, &at) {
                    continue;
                }
                let (gap, foot) = match read(&at, y, over) {
                    Read::Over { gap, foot } => (gap, foot),
                    Read::Past { gap } if over.whole => return Lie::Apart { at, gap },
                    Read::Past { .. } | Read::Nowhere => continue,
                };
                // Moving a point changes its distance from a surface by no
                // more than the way moved.
                if gap > reach && (simple || !over.parts || gap > over.within.diagonal() + reach) {
                    return Lie::Apart { at, gap };
                }
                readings.push(Reading {
                    at,
                    gap,
                    of_a,
                    uv,
                    foot,
                });
            }
        }
        if !readings.is_empty() || over.windows {
            break;
        }
    }
    verdict(a, b, over, &readings)
}

/// What the readings say together.
fn verdict(a: &Area<'_>, b: &Area<'_>, over: &Over, readings: &[Reading]) -> Lie {
    let reach = over.reach;
    let widest = |rs: &mut dyn Iterator<Item = &Reading>| {
        rs.max_by(|x, y| x.gap.total_cmp(&y.gap))
            .map(|r| (r.at, r.gap))
    };
    let Some((at, gap)) = widest(&mut readings.iter()) else {
        return Lie::NothingShared;
    };
    if gap <= reach {
        return if readings.iter().any(|r| holds_beside(r, a, b, over)) {
            Lie::Same { widest: gap }
        } else {
            Lie::NothingShared
        };
    }
    if !readings.iter().any(|r| r.gap <= reach) {
        return Lie::Apart { at, gap };
    }
    // Some within and some not: only points both faces cover count.
    let both = |r: &&Reading| {
        let (own, other) = if r.of_a { (a, b) } else { (b, a) };
        r.uv.is_some_and(|uv| (own.covers)(uv)) && (other.covers)(r.foot)
    };
    let shared: Vec<&Reading> = readings.iter().filter(both).collect();
    let Some((at, gap)) = widest(&mut shared.iter().copied()) else {
        return Lie::NothingShared;
    };
    if gap <= reach {
        return Lie::Same { widest: gap };
    }
    let one_place = shared
        .iter()
        .find(|r| r.gap <= reach && holds_beside(r, a, b, over));
    match one_place {
        Some(r) => Lie::OverPart {
            within: r.at,
            beyond: at,
        },
        None => Lie::Apart { at, gap },
    }
}

/// Whether the two are still one place beside a point where they are: they
/// share an area there, and don't just cross, touch or share an edge.
fn holds_beside(r: &Reading, a: &Area<'_>, b: &Area<'_>, over: &Over) -> bool {
    let (own, other) = if r.of_a { (a, b) } else { (b, a) };
    // A point of a face's boundary has no place in its own chart here, but
    // its foot on the other does.
    let ((u, v), on, off) = match r.uv {
        Some(uv) => (uv, own, other),
        None => (r.foot, other, own),
    };
    let ((u0, u1), (v0, v1)) = on.window;
    let (du, dv) = ((u1 - u0) * BESIDE, (v1 - v0) * BESIDE);
    // A free-form chart ends at its window; step inward from there.
    let inward = |x: f64, d: f64, lo: f64, hi: f64| {
        if on.surface.is_free_form() && (x + d < lo || x + d > hi) {
            x - d
        } else {
            x + d
        }
    };
    let steps = [(du, 0.0), (-du, 0.0), (0.0, dv), (0.0, -dv)].map(|(x, y)| {
        on.surface
            .point_at(inward(u, x, u0, u1), inward(v, y, v0, v1))
    });
    let from = on.surface.point_at(u, v);
    let (across, along) = (from.distance_to(&steps[0]), from.distance_to(&steps[2]));
    let pinched = across.min(along) < PINCHED * across.max(along);
    let steps = match pinched {
        true => steps_in_space(on, &from, BESIDE * least_diagonal(a, b)),
        false => Some(steps),
    };
    // Where the surface has no normal the point is no evidence.
    steps.is_some_and(|steps| {
        steps
            .iter()
            .all(|p| matches!(read(p, off, over), Read::Over { gap, .. } if gap <= over.reach))
    })
}

/// Four points of a surface `step` from `p` of it, two ways at right angles.
/// Beside a pole a chart's own directions say nothing: one goes nowhere and
/// the other runs along whichever meridian the point was read on, which may
/// be the very curve two faces cross in. `None` where the surface has no
/// normal (a cone's tip).
fn steps_in_space(on: &Area<'_>, p: &Point3, step: f64) -> Option<[Point3; 4]> {
    let (u, v) = on.surface.closest_point(p)?;
    let normal = crate::geometry::chart::unit_normal(on.surface, (u, v))?;
    let (one, two) = orthonormal_basis(normal);
    let foot = |to: Vec3| {
        let (u, v) = on.surface.closest_point(&(*p + to))?;
        let q = on.surface.point_at(u, v);
        // Past a bounded surface's end the foot stays behind.
        (2.0 * q.distance_to(p) > step).then_some(q)
    };
    let mut steps = [*p; 4];
    for (k, way) in [one, -one, two, -two].into_iter().enumerate() {
        steps[k] = foot(way * step).or_else(|| foot(way * -step))?;
    }
    Some(steps)
}

/// The smaller face's size.
fn least_diagonal(a: &Area<'_>, b: &Area<'_>) -> f64 {
    a.reach_box.diagonal().min(b.reach_box.diagonal())
}

/// `n` by `n` points inside an area's window.
fn grid<'a>(
    area: &'a Area<'_>,
    n: usize,
) -> impl Iterator<Item = (Option<(f64, f64)>, Point3)> + 'a {
    let ((u0, u1), (v0, v1)) = area.window;
    let at = move |lo: f64, hi: f64, i: usize| lo + (hi - lo) * (i as f64 + 0.5) / n as f64;
    (0..n * n).map(move |k| {
        let (u, v) = (at(u0, u1, k / n), at(v0, v1, k % n));
        (Some((u, v)), area.surface.point_at(u, v))
    })
}

#[cfg(test)]
#[path = "same_place_tests.rs"]
mod tests;
