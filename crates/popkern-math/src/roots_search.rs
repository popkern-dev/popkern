//! The search for roots by splitting the window (see [`super`]).

use super::{
    Bracket, Certainty, RootError, bernstein, most_changes, sign, sign_at, value_and_slope,
};
use crate::interval::Interval;

/// The most pieces looked at before giving up. Of 100,000 generated
/// equations the hardest took a tenth of it.
const PIECES: usize = 4096;

/// A piece is a cluster when every coefficient on it is within this many
/// times its own uncertainty of zero.
const NOISE: f64 = 8.0;

/// The search of a window, piece by piece.
pub(super) struct Search<'a, S> {
    pub(super) equation: &'a [Interval],
    pub(super) window: Interval,
    /// Two halves of a piece that share the place it is split at; `None`
    /// for one with no place between its ends.
    pub(super) split: S,
}

impl<S: Fn(Interval) -> Option<(Interval, Interval)>> Search<'_, S> {
    /// Every bracket, in order.
    pub(super) fn run(&self) -> Result<Vec<Bracket>, RootError> {
        let mut found: Vec<Bracket> = Vec::new();
        // The window's ends are places like any other: a root there is
        // bracketed on both sides.
        let mut start = self.window.lo();
        if let Some(near) = self.unclear_round(start) {
            self.settle(near, &mut found);
            start = near.hi();
        }
        let mut end = self.window.hi();
        let mut last = None;
        if end > start
            && let Some(near) = self.unclear_round(end)
        {
            end = near.lo();
            last = Some(near);
        }
        // Pieces still to look at, the first of them on top.
        let mut waiting: Vec<Interval> = Vec::new();
        waiting.extend(Interval::try_new(start, end).ok().filter(|_| start < end));
        let mut looked = 0;
        while let Some(piece) = waiting.pop() {
            looked += 1;
            if looked > PIECES {
                return Err(RootError::Unfinished { pieces: PIECES });
            }
            if self.settled(piece, &mut found) {
                continue;
            }
            let halves = (self.split)(piece).filter(|_| piece.width() > 4.0 * self.grain());
            let Some((left, right)) = halves else {
                self.settle(piece, &mut found);
                continue;
            };
            let near = [left.hi(), right.lo()].map(|at| self.unclear_round(at));
            let Some(near) = near.into_iter().flatten().reduce(Interval::hull) else {
                waiting.extend([right, left]);
                continue;
            };
            let near = near.intersect(piece).unwrap_or(piece);
            let outside = |lo: f64, hi: f64| Interval::try_new(lo, hi).ok().filter(|_| lo < hi);
            waiting.extend(outside(near.hi(), piece.hi()));
            if near == piece {
                self.settle(piece, &mut found);
                continue;
            }
            // Taken before what lies after it, and after what lies before.
            let before = outside(piece.lo(), near.lo());
            waiting.push(near);
            waiting.extend(before);
        }
        if let Some(near) = last.filter(|near| near.hi() > start) {
            self.settle(near, &mut found);
        }
        found.sort_by(|a, b| a.span.lo().total_cmp(&b.span.lo()));
        Ok(counted(self.equation, joined(found)))
    }

    /// The rounding of a place in the window: two nearer than this are not
    /// told apart.
    fn grain(&self) -> f64 {
        (self.window.mag() * f64::EPSILON).max(f64::MIN_POSITIVE)
    }

    /// The least bracket round `at`, by doubling, at both ends of which the
    /// equation is told from zero; `None` when it is at `at` itself. It
    /// stops a window's width away.
    fn unclear_round(&self, at: f64) -> Option<Interval> {
        if sign_at(self.equation, at).is_some() {
            return None;
        }
        let clear = |way: f64| {
            let furthest = self.window.width();
            let mut step = self.grain();
            loop {
                let x = at + way * step;
                if step >= furthest || sign_at(self.equation, x).is_some() {
                    return x;
                }
                step *= 2.0;
            }
        };
        Some(Interval::spanning(clear(-1.0), clear(1.0)))
    }

    /// Whether `piece` is settled: it holds no root, one, or some that
    /// cannot be told apart. Those found are added.
    fn settled(&self, piece: Interval, found: &mut Vec<Bracket>) -> bool {
        let (c, n) = bernstein(self.equation, piece);
        let c = &c[..=n];
        let changes = most_changes(c);
        let crosses = matches!((sign(c[0]), sign(c[n])), (Some(a), Some(b)) if a != b);
        match changes {
            0 => true,
            1 if crosses => {
                self.settle(piece, found);
                true
            }
            _ => {
                let noise = c.iter().all(|c| c.mag() <= NOISE * c.width());
                if noise {
                    self.settle(piece, found);
                }
                noise
            }
        }
    }

    /// Add what `piece` holds, taken as it is.
    fn settle(&self, piece: Interval, found: &mut Vec<Bracket>) {
        let (c, n) = bernstein(self.equation, piece);
        let ends = (sign(c[0]), sign(c[n]));
        let count = most_changes(&c[..=n]);
        let crosses = matches!(ends, (Some(a), Some(b)) if a != b);
        match count {
            0 => {}
            1 if crosses => found.push(Bracket {
                span: self.narrowed(piece),
                certainty: Certainty::Simple,
            }),
            count => found.push(Bracket {
                span: piece,
                certainty: Certainty::Cluster { count, crosses },
            }),
        }
    }

    /// The bracket of a simple root, narrowed while that gains anything:
    /// Newton's step over all of it, else the part its sign says at a
    /// place between (two more are tried where the root is at the middle).
    fn narrowed(&self, mut span: Interval) -> Interval {
        let rises = sign_at(self.equation, span.hi());
        loop {
            let middle = Interval::point(span.mid());
            let (value, _) = value_and_slope(self.equation, middle);
            let (_, slope) = value_and_slope(self.equation, span);
            let mut next = (middle - value / slope).intersect(span).unwrap_or(span);
            for part in [0.5, 0.375, 0.625] {
                if 2.0 * next.width() <= span.width() {
                    break;
                }
                let at = span.lo() + part * span.width();
                if let Some(above) = sign_at(self.equation, at)
                    && let Some((left, right)) = span.split_at(at)
                {
                    let half = if Some(above) == rises { left } else { right };
                    next = next.intersect(half).unwrap_or(half);
                }
            }
            if 4.0 * next.width() > 3.0 * span.width() {
                return next;
            }
            span = next;
        }
    }
}

/// Clusters that share an end are one: the place between them was told
/// from zero, but only just.
fn joined(found: Vec<Bracket>) -> Vec<Bracket> {
    let mut out: Vec<Bracket> = Vec::with_capacity(found.len());
    for next in found {
        if let Some(last) = out.last_mut()
            && let Certainty::Cluster { count, crosses } = &mut last.certainty
            && let Certainty::Cluster {
                count: more,
                crosses: too,
            } = next.certainty
            && let Some(span) = last.span.union(next.span)
        {
            last.span = span;
            *count += more;
            *crosses |= too;
            continue;
        }
        out.push(next);
    }
    out
}

/// The clusters' counts, held to what the equation can have: no more
/// roots in all than its degree, and an even number of them where it has
/// one sign on both sides, an odd one where it has two.
fn counted(equation: &[Interval], mut found: Vec<Bracket>) -> Vec<Bracket> {
    let sure = |b: &Bracket| match b.certainty {
        Certainty::Simple => 1,
        Certainty::Cluster { crosses, .. } => usize::from(crosses),
    };
    let taken: usize = found.iter().map(sure).sum();
    for bracket in &mut found {
        let own = sure(bracket);
        let ends = [bracket.span.lo(), bracket.span.hi()].map(|at| sign_at(equation, at));
        if let Certainty::Cluster { count, .. } = &mut bracket.certainty {
            *count = (*count).min(equation.len() - 1 + own - taken.min(equation.len() - 1));
            if let [Some(before), Some(after)] = ends
                && (*count % 2 == 1) != (before != after)
            {
                *count = count.saturating_sub(1);
            }
        }
    }
    found.retain(|b| {
        b.certainty
            != Certainty::Cluster {
                count: 0,
                crosses: false,
            }
    });
    found
}
