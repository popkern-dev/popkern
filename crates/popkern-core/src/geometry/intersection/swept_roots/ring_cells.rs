//! The cells a ring's circles are cut into, and the places in them where
//! roots meet.

use super::SweepDeclined;
use super::circles::{Circles, Jet};
use super::ring_boxes::Boxes;
use super::wave::Wave;
use crate::geometry::Point3;
use popkern_math::PortableMath;
use popkern_math::interval::Interval;
use popkern_math::periodic::angle_near;
use popkern_math::roots::{Certainty, Roots as Found, derivative, real_roots};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The widest cell in which a place is solved for, and the narrowest ever
/// cut.
const PLACED: f64 = 2.0e-3;
const NARROWEST: f64 = 1.0e-10;
/// The widest cell looked at in small boxes.
const BOXED: f64 = 0.25;
/// How many cells off a place solved for may be.
const BESIDE: f64 = 16.0;
/// Where a circle's two halves are told apart, tried in turn until the
/// surface is met at neither end of them.
const STARTS: [f64; 5] = [0.3, 1.5, 2.6, 0.9, 2.05];

/// A bend under this share of the square of its parts is flat along a line.
const FLAT_BEND: f64 = 1.0e-6;
/// No start is this near a quarter turn, where the equation has no value.
const OFF_QUARTER: f64 = 0.01;

/// The angles `φ` a root or a few lie between, over a cell.
#[derive(Debug, Clone, Copy)]
pub(super) struct Bracket {
    pub lo: f64,
    pub hi: f64,
    pub alone: bool,
}

impl Bracket {
    pub(super) fn middle(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    /// `phi` moved by whole turns to lie nearest the bracket, if it is in
    /// it (or within `pad`).
    pub(super) fn holds(&self, phi: f64, pad: f64) -> Option<f64> {
        let near = angle_near(phi, self.middle());
        (near >= self.lo - pad && near <= self.hi + pad).then_some(near)
    }
}

#[derive(Debug, Clone)]
pub(super) struct Cell {
    pub span: (f64, f64),
    pub brackets: Vec<Bracket>,
    /// The places solved for where roots meet in it.
    pub places: Vec<Place>,
}

impl Cell {
    /// The cell, `by` further round.
    pub(super) fn turned(&mut self, by: f64) {
        self.span = (self.span.0 + by, self.span.1 + by);
        for p in &mut self.places {
            p.theta += by;
        }
    }

    pub(super) fn settled(&self) -> bool {
        self.places.is_empty() && self.brackets.iter().all(|b| b.alone)
    }
}

/// Where roots meet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Place {
    pub theta: f64,
    pub phi: f64,
    /// The bracket it was found in: a root in there runs into it.
    pub held: (f64, f64),
    pub what: Meeting,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Meeting {
    Turn,
    Cross,
    /// The surfaces touch from one side.
    Touch,
}

/// How near the ring and the surface are at a place, and whether that is
/// the same place, near a touch, or apart.
pub(super) struct Nearness<'a> {
    pub gap: &'a dyn Fn(Point3) -> f64,
    /// Within this the two meet there; past it, up to `reach`, it is too
    /// close to a touch to tell.
    pub same: f64,
    pub reach: f64,
}

impl Circles {
    /// The root of the circle at `θ` nearest `guess`, `guess` itself where
    /// none is told apart.
    pub(super) fn root_beside(&self, theta: f64, guess: f64) -> f64 {
        let found = brackets(&self.wave(Interval::point(theta)));
        let alone = found.into_iter().flatten().filter(|b| b.alone);
        let away = |x: &f64| (x - guess).abs();
        alone
            .map(|b| self.root_in(theta, b).unwrap_or_else(|| b.middle()))
            .map(|x| angle_near(x, guess))
            .min_by(|a, b| away(a).total_cmp(&away(b)))
            .unwrap_or(guess)
    }

    /// Where the circle at `θ` runs level with the surface.
    pub(super) fn levels(&self, theta: f64) -> Vec<f64> {
        let found = brackets(&self.wave(Interval::point(theta)).slope());
        let middles = found.into_iter().flatten().map(|b| b.middle());
        middles.collect()
    }

    /// The one root of the circle at `θ` in a bracket it is alone in.
    pub(super) fn root_in(&self, theta: f64, bracket: Bracket) -> Option<f64> {
        let wave = self.wave(Interval::point(theta));
        let slope = wave.slope();
        let (mut lo, mut hi) = (bracket.lo, bracket.hi);
        let rises = wave.at(hi) > 0.0;
        if (wave.at(lo) > 0.0) == rises {
            // Rounding at an end the root has all but reached.
            let nearer = wave.at(lo).abs() < wave.at(hi).abs();
            return Some(if nearer { lo } else { hi });
        }
        let mut phi = bracket.middle();
        for _ in 0..100 {
            let f = wave.at(phi);
            if (f > 0.0) == rises {
                hi = phi;
            } else {
                lo = phi;
            }
            let next = phi - f / slope.at(phi);
            let next = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
            let step = (next - phi).abs();
            phi = next;
            if step <= 4.0 * f64::EPSILON * (1.0 + phi.abs()) {
                return Some(phi);
            }
        }
        Some(phi)
    }
}

/// The index of the angle nearest `phi`, going round.
pub(super) fn nearest(phi: f64, angles: &[f64]) -> Option<usize> {
    let away = |k: &usize| (angle_near(angles[*k], phi) - phi).abs();
    (0..angles.len())
        .filter(|&k| angles[k].is_finite())
        .min_by(|a, b| away(a).total_cmp(&away(b)))
}

/// The brackets of a wave's roots; `None` where it may be zero wherever its
/// halves are told apart.
fn brackets(wave: &Wave) -> Option<Vec<Bracket>> {
    let whole = |start: f64| -> Option<Vec<Bracket>> {
        let mut out = Vec::new();
        for start in [start, start + PI] {
            let equation = wave.seen_from(start).equation();
            let edge = |s: f64| {
                let sum = |x: Interval, c: &Interval| x.scale(s) + *c;
                !equation
                    .iter()
                    .rev()
                    .fold(Interval::ZERO, sum)
                    .contains_zero()
            };
            if !(edge(1.0) && edge(-1.0)) {
                return None;
            }
            let Ok(Found::Brackets(found)) = real_roots(&equation, Interval::spanning(-1.0, 1.0))
            else {
                return None;
            };
            let angle = |s: f64| start + 2.0 * s.clamp(-1.0, 1.0).patan();
            for b in found {
                let alone = match b.certainty {
                    Certainty::Simple => true,
                    // Steady over the whole bracket, it holds no second.
                    Certainty::Cluster { crosses, .. } => crosses && steady(&equation, b.span),
                };
                out.push(Bracket {
                    lo: angle(b.span.lo()),
                    hi: angle(b.span.hi()),
                    alone,
                });
            }
        }
        Some(out)
    };
    debug_assert!(
        STARTS
            .iter()
            .all(|s| *s < PI && (s - FRAC_PI_2).abs() > OFF_QUARTER)
    );
    STARTS.iter().find_map(|&s| whole(s))
}

/// Whether the equation only rises, or only falls, over `span`.
fn steady(equation: &[Interval], span: Interval) -> bool {
    let slope = derivative(equation);
    let sum = |x: Interval, c: &Interval| x * span + *c;
    let over = slope.iter().rev().fold(Interval::ZERO, sum);
    !over.contains_zero()
}

/// Cut `span` until each cell is settled, or what meets in it is known.
pub(super) fn settle(
    boxes: &Boxes,
    near: &Nearness,
    (lo, hi): (f64, f64),
    out: &mut Vec<Cell>,
) -> Result<(), SweepDeclined> {
    let circles = boxes.circles;
    let wide = hi - lo;
    let middle = 0.5 * (lo + hi);
    if let Some(found) = brackets(&circles.wave(Interval::spanning(lo, hi))) {
        let found = told_apart(boxes, (lo, hi), found);
        let mut places = Vec::new();
        let mut open = false;
        for b in found.iter().filter(|b| !b.alone) {
            match place_in(circles, near, middle, wide, b)? {
                Some(place) => places.push(place),
                None => open = true,
            }
        }
        if !open {
            out.push(Cell {
                span: (lo, hi),
                brackets: found,
                places,
            });
            return Ok(());
        }
    }
    if wide < NARROWEST {
        return Err(SweepDeclined::Unsettled);
    }
    settle(boxes, near, (lo, middle), out)?;
    settle(boxes, near, (middle, hi), out)
}

/// The brackets, each that holds more than one root taken with those beside
/// it and looked at again in small boxes.
///
/// No range looked at reaches past the middle of the gap to the next bracket,
/// going round: one that did found the neighbour's roots as well, and one
/// longer than a turn its own twice (a cone's section of a ring came out as
/// the same loop twice over, corpus FT-X 1031).
fn told_apart(boxes: &Boxes, span: (f64, f64), mut found: Vec<Bracket>) -> Vec<Bracket> {
    if span.1 - span.0 > BOXED {
        return found;
    }
    from_the_widest_gap(&mut found);
    let mut out: Vec<Bracket> = Vec::with_capacity(found.len());
    let mut k = 0;
    while k < found.len() {
        // Those within a bracket's width of a doubtful one go with it.
        let (mut lo, mut hi, mut doubt) = (found[k].lo, found[k].hi, !found[k].alone);
        let mut next = k + 1;
        while let Some(b) = found.get(next) {
            let pad = (hi - lo).max(b.hi - b.lo);
            if !(doubt || !b.alone) || b.lo - hi > pad {
                break;
            }
            (lo, hi, doubt) = (lo.min(b.lo), hi.max(b.hi), true);
            next += 1;
        }
        let pad = 0.5 * (hi - lo) + (span.1 - span.0);
        let before = k.checked_sub(1).map(|j| found[j].hi);
        let before = before.unwrap_or(found[found.len() - 1].hi - TAU);
        let after = found.get(next).map_or(found[0].lo + TAU, |b| b.lo);
        let (from, to) = (0.5 * (before + lo), 0.5 * (hi + after));
        let range = (from.max(lo - pad), to.min(hi + pad));
        let again = doubt.then(|| boxes.roots(span, range));
        match again.flatten() {
            Some(roots) => out.extend(roots),
            None => out.extend_from_slice(&found[k..next]),
        }
        k = next;
    }
    out
}

/// The brackets in order round the circle, the widest gap between the last
/// and the first.
fn from_the_widest_gap(found: &mut [Bracket]) {
    found.sort_by(|a, b| a.lo.total_cmp(&b.lo));
    let n = found.len();
    let gap = |k: &usize| match k {
        0 => found[0].lo + TAU - found[n - 1].hi,
        k => found[*k].lo - found[k - 1].hi,
    };
    let Some(first) = (0..n).max_by(|a, b| gap(a).total_cmp(&gap(b))) else {
        return;
    };
    for b in &mut found[..first] {
        (b.lo, b.hi) = (b.lo + TAU, b.hi + TAU);
    }
    found.rotate_left(first);
}

/// Where the roots in `bracket` meet, if the cell is narrow enough to say.
fn place_in(
    circles: &Circles,
    near: &Nearness,
    theta: f64,
    wide: f64,
    bracket: &Bracket,
) -> Result<Option<Place>, SweepDeclined> {
    if wide > PLACED {
        return Ok(None);
    }
    // Both roots that meet at `p`: they part from it evenly.
    let held = |p: f64| {
        let far = (bracket.hi - p).abs().max((bracket.lo - p).abs());
        (p - 2.0 * far, p + 2.0 * far)
    };
    let long = bracket.hi - bracket.lo;
    let at = (theta, bracket.middle());
    let here = |(t, p): (f64, f64), cells: f64| {
        (t - theta).abs() <= cells * wide && (p - at.1).abs() <= BESIDE * long.max(wide)
    };
    if let Some((t, p)) = circles.flat_beside(at).filter(|&f| here(f, BESIDE)) {
        let gap = (near.gap)(circles.point(t, p));
        if gap <= near.same {
            let Jet {
                second: [tt, tp, pp],
                ..
            } = circles.jet(t, p);
            let bend = tt * pp - tp * tp;
            // Flat along a line too, or no bend to go by.
            if bend.abs() <= FLAT_BEND * (tt.abs() + pp.abs()).powi(2) {
                return Err(SweepDeclined::NearTouch);
            }
            let what = if bend > 0.0 {
                Meeting::Touch
            } else {
                Meeting::Cross
            };
            return Ok(Some(Place {
                theta: t,
                phi: p,
                held: held(p),
                what,
            }));
        }
        if gap <= near.reach {
            return Err(SweepDeclined::NearTouch);
        }
    }
    if wide > NARROWEST {
        return Ok(None);
    }
    Ok(circles
        .turn_beside(at)
        .filter(|&f| here(f, 64.0 * BESIDE))
        .map(|(t, p)| Place {
            theta: t,
            phi: p,
            held: held(p),
            what: Meeting::Turn,
        }))
}

/// The places of neighbouring cells, each once, with all that is held.
pub(super) fn places_of(rough: &[Cell]) -> Vec<Place> {
    let mut out: Vec<Place> = Vec::new();
    for p in rough.iter().flat_map(|c| &c.places) {
        let same = out.iter_mut().find(|q| {
            let q_middle = 0.5 * (q.held.0 + q.held.1);
            let shift = angle_near(p.phi, q_middle) - p.phi;
            p.held.0 + shift <= q.held.1 && p.held.1 + shift >= q.held.0
        });
        match same {
            Some(q) => {
                let shift = angle_near(p.phi, 0.5 * (q.held.0 + q.held.1)) - p.phi;
                q.held.0 = q.held.0.min(p.held.0 + shift);
                q.held.1 = q.held.1.max(p.held.1 + shift);
            }
            None => out.push(*p),
        }
    }
    out
}
