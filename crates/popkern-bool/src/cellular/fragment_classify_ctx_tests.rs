//! What an offset pair says of a fragment.

use super::*;
use PointClassification::{Inside, OnBoundary, Outside};
use popkern_core::answer::UndecidedReason;

/// A side nothing reads used to count as "on the boundary", and the
/// fragment was kept or dropped as a coincident skin.
#[test]
fn a_side_nothing_reads_leaves_the_fragment_undecided() {
    let tied = Answer::Undecided(UndecidedReason::RaysUndecided {
        inside: 3,
        outside: 3,
    });
    for known in [Inside, Outside, OnBoundary].map(Answer::Known) {
        assert_eq!(pair_class(tied, known), (tied, None));
        assert_eq!(pair_class(known, tied), (tied, None));
    }
}

#[test]
fn a_read_pair_says_where_the_fragment_lies() {
    let pair = |p, m| pair_class(Answer::Known(p), Answer::Known(m));
    assert_eq!(pair(Inside, Inside), (Answer::Known(Inside), None));
    assert_eq!(pair(Outside, Outside), (Answer::Known(Outside), None));
    let on = Answer::Known(OnBoundary);
    assert_eq!(pair(Outside, Inside), (on, Some(true)));
    assert_eq!(pair(Inside, Outside), (on, Some(false)));
    assert_eq!(pair(Outside, OnBoundary), (on, None));
}
