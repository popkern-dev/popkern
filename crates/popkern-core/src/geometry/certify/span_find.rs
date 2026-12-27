//! The knot spans of a curve, or of one side of a patch, that a parameter
//! lies in: found by halving, so that a curve of thousands of spans costs a
//! piece of it no more than a short one does.

use popkern_math::interval::Interval;

/// The first and last spans that are not empty, among `degree..num`.
fn ends(degree: usize, knots: &[f64], num: usize) -> Option<(usize, usize)> {
    let (lo, hi) = (*knots.get(degree)?, *knots.get(num)?);
    let first = knots.partition_point(|&k| k <= lo).checked_sub(1)?;
    let last = knots.partition_point(|&k| k < hi).checked_sub(1)?;
    (lo < hi).then_some((first, last))
}

/// The spans that are not empty and whose closed intervals meet `t`, the
/// first and last reaching on past the curve's ends.
pub(super) fn spans_meeting(degree: usize, knots: &[f64], num: usize, t: Interval) -> Vec<usize> {
    let Some((first, last)) = ends(degree, knots, num) else {
        return Vec::new();
    };
    let from = knots.partition_point(|&k| k < t.lo()).saturating_sub(1);
    let to = knots.partition_point(|&k| k <= t.hi()).saturating_sub(1);
    (from.clamp(first, last)..=to.clamp(first, last))
        .filter(|&k| knots[k] < knots[k + 1])
        .collect()
}

/// The one span that holds all of `t`, a knot closing the span before it as
/// well as opening its own; `Err` with whether there are spans at all where
/// `t` lies in several.
pub(super) fn span_holding(
    degree: usize,
    knots: &[f64],
    num: usize,
    t: Interval,
) -> Result<usize, Straddles> {
    let (first, last) = ends(degree, knots, num).ok_or(Straddles::NoSpans)?;
    let locate = |x: f64| {
        let k = knots.partition_point(|&k| k <= x).saturating_sub(1);
        k.clamp(first, last)
    };
    let (a, b) = (locate(t.lo()), locate(t.hi()));
    if a == b || t.hi() == knots[a + 1] {
        Ok(a)
    } else {
        Err(Straddles::Several)
    }
}

/// Why no one span holds a parameter range.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Straddles {
    /// Every span is empty.
    NoSpans,
    /// A knot lies inside it.
    Several,
}

impl From<Straddles> for super::CertifyDecline {
    fn from(why: Straddles) -> Self {
        match why {
            Straddles::NoSpans => Self::MalformedNurbs,
            Straddles::Several => Self::SpanStraddle,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Halving finds what looking at every span finds: over repeated knots,
    /// on knots, between them and past either end.
    #[test]
    fn halving_finds_the_spans_a_search_through_all_finds() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.5, 3.0, 3.0, 3.0];
        let (degree, num) = (2, 6);
        let spans: Vec<usize> = (degree..num).filter(|&k| knots[k] < knots[k + 1]).collect();
        let (first, last) = (spans[0], spans[spans.len() - 1]);
        let places = [-1.0, 0.0, 0.4, 1.0, 1.7, 2.5, 2.9, 3.0, 4.0];
        for (i, &lo) in places.iter().enumerate() {
            for &hi in &places[i..] {
                let meets = |k: &usize| {
                    (hi >= knots[*k] || *k == first) && (lo <= knots[*k + 1] || *k == last)
                };
                let all: Vec<usize> = spans.iter().copied().filter(meets).collect();
                let t = Interval::spanning(lo, hi);
                assert_eq!(spans_meeting(degree, &knots, num, t), all, "{lo} {hi}");
                let of = |x: f64| spans.iter().copied().find(|&k| x < knots[k + 1]);
                let (a, b) = (of(lo).unwrap_or(last), of(hi).unwrap_or(last));
                let one = (a == b || hi == knots[a + 1]).then_some(a);
                assert_eq!(span_holding(degree, &knots, num, t).ok(), one, "{lo} {hi}");
            }
        }
        let empty = [1.0; 4];
        let none = span_holding(1, &empty, 2, Interval::point(1.0));
        assert_eq!(none, Err(Straddles::NoSpans));
        assert!(spans_meeting(1, &empty, 2, Interval::point(1.0)).is_empty());
    }
}
