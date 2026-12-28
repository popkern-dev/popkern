//! The way a run leaves its ends, where it bends beside them.
//!
//! A run is read at sixteenths of its length and, beside them, a thousandth
//! in from each end for the direction there. That direction was believed only
//! within the cone of the first sixteenth's chord: a sample projected across
//! a chart's seam points across it. A curve that turned 64 degrees in its
//! first sixteenth, round a ball's pole from a node beside it, lost its true
//! direction so, was read along the chord and put on its neighbour's other
//! side: two arms of a crossing changed places and the face was walked as
//! one loop (corpus SB-V 2024). The end segment is halved toward the end
//! instead, until its chord runs along the direction. A bend settles so. A
//! stray sample never does, and leaves the run as it was.

/// The cosine two directions agree within: 18 degrees, well past the chord
/// error of a sixteenth of an even curve.
const AGREEMENT: f64 = 0.95;
/// Halvings of an end segment: from a sixteenth of the run to four times the
/// distance the direction is read over, so that the two are read apart.
const HALVINGS: usize = 4;

/// The chart point a share `x` of the run from its start, found from a chart
/// point near it.
pub(super) type At<'a> = dyn Fn(f64, (f64, f64)) -> Option<(f64, f64)> + 'a;

/// Whether two unit directions run one way.
pub(super) fn agree(a: (f64, f64), b: (f64, f64)) -> bool {
    a.0 * b.0 + a.1 * b.1 > AGREEMENT
}

/// The unit direction from `a` to `b`; `None` where they are one point.
pub(super) fn direction(a: (f64, f64), b: (f64, f64)) -> Option<(f64, f64)> {
    let (du, dv) = (b.0 - a.0, b.1 - a.1);
    let length = (du * du + dv * dv).sqrt();
    (length > 1e-13).then(|| (du / length, dv / length))
}

/// Adds to `run` the points its end segments bend through. `refined` are the
/// samples its directions are read from, first and last, and `stations` the
/// share of the run each end segment covers.
pub(super) fn follow_bends(
    run: &mut Vec<(f64, f64)>,
    refined: ((f64, f64), (f64, f64)),
    stations: (f64, f64),
    at: &At<'_>,
) {
    let [first, second, .., before, last] = run[..] else {
        return;
    };
    let head = bend((first, second), refined.0, stations.0, at);
    let from_end = |x: f64, seed: (f64, f64)| at(1.0 - x, seed);
    let mut tail = bend((last, before), refined.1, stations.1, &from_end);
    tail.reverse();
    let end = run.len() - 1;
    run.splice(end..end, tail);
    run.splice(1..1, head);
}

/// The points between `end` and `next`, nearest `end` first, the segment
/// between the two bends through on its way out along `refined`; none where
/// it does not bend, or does not settle.
fn bend(
    (end, next): ((f64, f64), (f64, f64)),
    refined: (f64, f64),
    station: f64,
    at: &At<'_>,
) -> Vec<(f64, f64)> {
    let Some(way) = direction(end, refined) else {
        return Vec::new();
    };
    let along = |p: (f64, f64)| direction(end, p).is_some_and(|d| agree(way, d));
    let mut passed = vec![next];
    let mut share = station;
    for _ in 0..HALVINGS {
        let nearest = passed[passed.len() - 1];
        if along(nearest) {
            break;
        }
        share *= 0.5;
        let Some(p) = at(share, nearest) else {
            return Vec::new();
        };
        passed.push(p);
    }
    if !along(passed[passed.len() - 1]) {
        return Vec::new();
    }
    passed.reverse();
    passed.pop();
    passed
}

#[cfg(test)]
mod tests {
    use super::*;

    const STATIONS: usize = 16;

    fn bent(at: &At<'_>) -> (usize, Vec<(f64, f64)>) {
        let of = |x: f64| at(x, (0.0, 0.0)).expect("a point");
        let mut run: Vec<_> = (0..=STATIONS)
            .map(|k| of(k as f64 / STATIONS as f64))
            .collect();
        let refined = (of(1e-3), of(1.0 - 1e-3));
        let before = run.len();
        let station = 1.0 / STATIONS as f64;
        follow_bends(&mut run, refined, (station, station), at);
        (run.len() - before, run)
    }

    /// A curve leaving downward and turning up within its first sixteenth is
    /// read the way it leaves, at whichever end it turns.
    #[test]
    fn a_bend_beside_an_end_is_followed_to_it() {
        let hook = |x: f64| (x, 3.0 * x * x / 0.05 - x);
        let (added, run) = bent(&|x, _| Some(hook(x)));
        assert!(added > 0);
        let leaves = direction(run[0], run[1]).expect("a way");
        assert!(leaves.1 < 0.0, "it leaves downward: {leaves:?}");
        assert!(run.windows(2).all(|w| w[0].0 < w[1].0), "in order: {run:?}");
        let (added_last, run) = bent(&|x, _| Some(hook(1.0 - x)));
        assert_eq!(added_last, added);
        let end = run.len() - 1;
        let leaves = direction(run[end], run[end - 1]).expect("a way");
        assert!(leaves.1 < 0.0, "and at its other end: {leaves:?}");
    }

    #[test]
    fn an_even_curve_is_left_as_it_was_read() {
        assert_eq!(bent(&|x, _| Some((x, 0.2 * x * x))).0, 0);
    }

    /// The sample beside the end read a period off, over the chart's seam,
    /// is no bend.
    #[test]
    fn a_sample_across_the_seam_bends_nothing() {
        let folded = |x: f64| (if x > 0.0 && x < 2e-3 { x - 1.0 } else { x }, 0.1 * x);
        assert_eq!(bent(&|x, _| Some(folded(x))).0, 0);
    }
}
