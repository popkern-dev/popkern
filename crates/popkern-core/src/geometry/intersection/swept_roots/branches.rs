//! The curve's branches, before a point of it is worked out.
//!
//! The line at `θ` meets the round surface where `a t² + b t + c = 0`, the
//! three waves in `θ`. How many times it does changes only where
//! `D = b² − 4ac` changes sign, and `D` turns round only at the zeros of
//! its slope: those are found first, so between two of them there is one
//! change of sign or none, and no loop or gap is too small to be seen. At
//! each of them the line passes the surface at its nearest, and where that
//! is within reach the two are taken to touch: two branches cross there, or
//! nothing is.
//!
//! The two roots are told apart by the sign before the square root, which
//! holds along a branch even where `a` passes zero: one root then goes out
//! to infinity one way and comes back from the other, outside any window.

use super::level_shift::{Shift, Shifts};
use super::lines::Lines;
use super::runs::{End, EndKind, Roots, Stretch};
use super::wave::{Wave, Zeros};
use crate::geometry::Point3;
use popkern_math::periodic::angle_from;
use popkern_math::roots::RootError;
use std::f64::consts::TAU;

/// Where a branch is cut: the angle, what is there, and the place's number
/// where a stretch goes on from it.
type Mark = (f64, EndKind, usize);

/// A place no stretch goes on from.
const NO_PLACE: usize = usize::MAX;

/// The three waves of the quadratic, and `D`.
#[derive(Debug, Clone)]
pub(super) struct Quadratic {
    a: Wave,
    b: Wave,
    c: Wave,
    d: Wave,
    /// What `D` is taken to be off by, beside a near touch.
    shifts: Shifts,
}

/// Why the branches were not told.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum NotTold {
    /// `D` is zero all round: the lines all touch the surface.
    TouchesAllRound,
    /// A branch runs along the edge of the window.
    AlongTheWindow,
    /// The equation for the places was not settled.
    Unsettled,
    /// Two places where the surfaces all but touch are too near each other.
    TwoPlacesInOne,
}

impl From<RootError> for NotTold {
    fn from(_: RootError) -> Self {
        Self::Unsettled
    }
}

impl Quadratic {
    pub(super) fn new([a, b, c]: [Wave; 3]) -> Self {
        let d = b.product(b).plus(times(a, c).times(-4.0));
        let shifts = Shifts::default();
        Self { a, b, c, d, shifts }
    }

    /// The same, `D` shifted to zero wherever it turns round within reach of
    /// it: the branches beside such a place cross there. The places are
    /// given with how far the surfaces are apart.
    pub(super) fn touching(
        &self,
        window: (f64, f64),
        gap: &dyn Fn(f64, f64) -> f64,
        (least, reach): (f64, f64),
    ) -> Result<(Self, f64), NotTold> {
        let mut out = self.clone();
        let mut widest = 0.0_f64;
        let Zeros::At(turns) = self.d.slope().zeros()? else {
            return Ok((out, widest));
        };
        let bend = self.d.slope().slope();
        for (theta, _) in &turns {
            let t = self.turning_root(*theta);
            let off = if t >= window.0 && t <= window.1 {
                gap(*theta, t)
            } else {
                f64::INFINITY
            };
            if !(off > least && off <= reach) {
                continue;
            }
            let shift = Shift::new(*theta, self.d.at(*theta), bend.at(*theta));
            let shift = shift.ok_or(NotTold::TwoPlacesInOne)?;
            // `D` turns round nowhere else in what the shift changes.
            if turns.iter().filter(|t| shift.reaches(t.0, 0.0)).count() > 1 {
                return Err(NotTold::TwoPlacesInOne);
            }
            out.shifts.with(shift).ok_or(NotTold::TwoPlacesInOne)?;
            widest = widest.max(off);
        }
        Ok((out, widest))
    }

    /// The root at `θ`, `upper` choosing the sign before the square root.
    pub(super) fn root(&self, theta: f64, upper: bool) -> f64 {
        let (a, b, c) = (self.a.at(theta), self.b.at(theta), self.c.at(theta));
        let root = (self.d.at(theta) - self.shifts.at(theta)[0])
            .max(0.0)
            .sqrt();
        let sum = if b > 0.0 { -b - root } else { -b + root };
        // The sum that does not cancel is `2a` times its own root, and the
        // other root is `2c` over it.
        if (b > 0.0) != upper {
            sum / (2.0 * a)
        } else if sum == 0.0 {
            0.0
        } else {
            2.0 * c / sum
        }
    }

    /// Where the two roots are one.
    pub(super) fn turning_root(&self, theta: f64) -> f64 {
        -self.b.at(theta) / (2.0 * self.a.at(theta))
    }

    /// Whether every line meets the surface twice.
    pub(super) fn always_twice(&self) -> bool {
        let turns = match self.d.slope().zeros() {
            Ok(Zeros::At(found)) => found,
            Ok(Zeros::Everywhere) | Err(_) => Vec::new(),
        };
        self.d.at(0.0) > 0.0 && turns.iter().all(|t| self.d.at(t.0) > 0.0)
    }

    /// Every stretch with `t` in `window`, and the angles of the crossings.
    /// `touches` says whether the line at `θ` passes the surface within
    /// reach at `t`; `singular` are the tips and poles on both surfaces, as
    /// `(θ, t, how far in t is the same place)`.
    pub(super) fn stretches(
        &self,
        window: (f64, f64),
        touches: &dyn Fn(f64, f64) -> bool,
        singular: &[(f64, f64, f64)],
    ) -> Result<Vec<Stretch>, NotTold> {
        let mut out = Vec::new();
        for (from, to) in self.sections(window, touches)? {
            for upper in [false, true] {
                self.cut((upper, from, to), window, singular, &mut out)?;
            }
        }
        Ok(out)
    }

    /// The angles between which the line meets the surface twice.
    fn sections(
        &self,
        window: (f64, f64),
        touches: &dyn Fn(f64, f64) -> bool,
    ) -> Result<Vec<(Mark, Mark)>, NotTold> {
        let turns = match self.d.slope().zeros()? {
            Zeros::Everywhere => Vec::new(),
            Zeros::At(found) => found,
        };
        if turns.is_empty() {
            let t = self.turning_root(0.0);
            return if touches(0.0, t) {
                Err(NotTold::TouchesAllRound)
            } else if self.d.at(0.0) > 0.0 {
                Ok(vec![WHOLE_TURN])
            } else {
                Ok(Vec::new())
            };
        }
        // D at each place it turns round: above zero, below, or a touch.
        let seen: Vec<(f64, f64)> = turns
            .iter()
            .map(|&(theta, _)| {
                let t = self.turning_root(theta);
                let inside = t.is_finite() && t >= window.0 && t <= window.1;
                let touch = inside && touches(theta, t);
                (theta, if touch { 0.0 } else { self.d.at(theta) })
            })
            .collect();
        let mut marks: Vec<(f64, EndKind, bool)> = Vec::new(); // angle, end, D above after it
        for (k, &(theta, d)) in seen.iter().enumerate() {
            let (mut next, d_next) = seen[(k + 1) % seen.len()];
            if next <= theta {
                next += TAU;
            }
            let middle = 0.5 * (theta + next);
            let after = |sign: f64| if sign == 0.0 { self.d.at(middle) } else { sign };
            if d == 0.0 {
                marks.push((theta, EndKind::Cross, after(d_next) > 0.0));
            }
            if d * d_next < 0.0 {
                marks.push((self.sign_change(theta, next), EndKind::Turn, d_next > 0.0));
            }
        }
        if marks.is_empty() {
            return Ok(if seen[0].1 > 0.0 {
                vec![WHOLE_TURN]
            } else {
                Vec::new()
            });
        }
        let n = marks.len();
        Ok((0..n)
            .filter(|&k| marks[k].2)
            .map(|k| {
                let (next, end, _) = marks[(k + 1) % n];
                let next = if k + 1 == n { next + TAU } else { next };
                ((marks[k].0, marks[k].1, k), (next, end, (k + 1) % n))
            })
            .collect())
    }

    /// The one zero of `D` between two angles where its signs differ.
    fn sign_change(&self, mut lo: f64, mut hi: f64) -> f64 {
        let rises = self.d.at(hi) > 0.0;
        for _ in 0..80 {
            let middle = 0.5 * (lo + hi);
            if (self.d.at(middle) > 0.0) == rises {
                hi = middle;
            } else {
                lo = middle;
            }
        }
        0.5 * (lo + hi)
    }

    /// The parts of one root's stretch inside the window, cut again where
    /// it passes a tip or a pole.
    fn cut(
        &self,
        (upper, from, to): (bool, Mark, Mark),
        window: (f64, f64),
        singular: &[(f64, f64, f64)],
        out: &mut Vec<Stretch>,
    ) -> Result<(), NotTold> {
        let (start, stop) = (from.0, to.0);
        let onto = |theta: f64| angle_from(theta, start);
        let within = |theta: &f64| *theta > start && *theta < stop;
        let mut cuts: Vec<Mark> = Vec::new();
        for edge in [window.0, window.1] {
            let level = self
                .a
                .times(edge * edge)
                .plus(self.b.times(edge))
                .plus(self.c);
            let Zeros::At(zeros) = level.zeros()? else {
                return Err(NotTold::AlongTheWindow);
            };
            for (theta, plain) in zeros {
                let theta = onto(theta);
                let [this, other] = [upper, !upper].map(|u| (self.root(theta, u) - edge).abs());
                if within(&theta) && this <= other {
                    if !plain {
                        return Err(NotTold::AlongTheWindow);
                    }
                    cuts.push((theta, EndKind::Window, NO_PLACE));
                }
            }
        }
        for &(theta, t, same) in singular {
            let theta = onto(theta);
            if within(&theta) && (self.root(theta, upper) - t).abs() <= same {
                cuts.push((theta, EndKind::Singular, NO_PLACE));
            }
        }
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        // A whole turn is cut first at its first cut, not where θ is zero.
        let mut marks = vec![from];
        if from.1 == EndKind::Join && !cuts.is_empty() {
            let (theta, end, place) = cuts.remove(0);
            marks = vec![(theta, end, place)];
            marks.extend(cuts);
            marks.push((theta + TAU, end, place));
        } else if from.1 == EndKind::Join {
            // Each root goes round on its own.
            let place = usize::from(upper);
            marks = vec![(from.0, from.1, place), (to.0, to.1, place)];
        } else {
            marks.extend(cuts);
            marks.push(to);
        }
        let end = |(theta, kind, place): Mark| End {
            theta,
            kind,
            place,
            root: match kind {
                EndKind::Turn | EndKind::Cross => self.turning_root(theta),
                EndKind::Join | EndKind::Window | EndKind::Singular => self.root(theta, upper),
            },
        };
        for pair in marks.windows(2) {
            let t = self.root(0.5 * (pair[0].0 + pair[1].0), upper);
            if t >= window.0 && t <= window.1 {
                out.push(Stretch {
                    branch: usize::from(upper),
                    from: end(pair[0]),
                    to: end(pair[1]),
                });
            }
        }
        Ok(())
    }
}

/// A branch met all the way round: it goes on from its end to its start.
const WHOLE_TURN: (Mark, Mark) = (
    (0.0, EndKind::Join, NO_PLACE),
    (TAU, EndKind::Join, NO_PLACE),
);

/// The lines with where they meet the round surface.
pub(super) struct LineRoots<'a> {
    pub lines: &'a Lines,
    pub quadratic: &'a Quadratic,
}

impl Roots for LineRoots<'_> {
    fn root(&self, theta: f64, branch: usize) -> f64 {
        self.quadratic.root(theta, branch == 1)
    }

    fn point(&self, theta: f64, t: f64) -> Point3 {
        self.lines.point(theta, t)
    }
}

/// `a·c` where one of the two is a constant: a cylinder's lines all run one
/// way, and a cone's all start at its tip.
fn times(a: Wave, c: Wave) -> Wave {
    let constant = |w: &Wave| w.0[1..].iter().all(|k| k.mag() < f64::MIN_POSITIVE);
    let [low, high] = if constant(&a) { [a, c] } else { [c, a] };
    Wave(high.0.map(|k| k * low.0[0]))
}
