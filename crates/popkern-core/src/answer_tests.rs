//! Each way of using an undecided answer, and what it records.

use super::*;
use crate::decision::{DecisionKind, record};

const REASON: UndecidedReason = UndecidedReason::EndsAlike { gap: 0.0 };

#[test]
fn a_known_answer_asks_nothing_and_records_nothing() {
    let (value, log) = record(|| {
        let asked = Answer::Known(3).or_ask(|_| panic!("a known answer was asked again"));
        let kept = asked.or_decline(|_| "declined").expect("known");
        Answer::Known(kept).assume(9, Assumption::registered("test only"))
    });
    assert_eq!(value, 3);
    assert!(log.records().is_empty(), "{log:?}");
}

#[test]
fn a_stronger_test_decides_or_leaves_it_undecided() {
    assert_eq!(
        Answer::Undecided(REASON).or_ask(|_| Answer::Known(true)),
        Answer::Known(true)
    );
    let still: Answer<bool> = Answer::Undecided(REASON).or_ask(Answer::Undecided);
    assert_eq!(still, Answer::Undecided(REASON));
    assert_eq!(still.map(|b| !b).known(), None);
}

#[test]
fn declining_records_the_reason() {
    let (declined, log) = record(|| Answer::<bool>::Undecided(REASON).or_decline(|r| r));
    assert_eq!(declined, Err(REASON));
    let [r] = log.records() else {
        panic!("one record: {log:?}")
    };
    assert_eq!(
        (r.site, r.kind),
        ("Answer::Undecided", DecisionKind::Undecided)
    );
}

#[test]
fn assuming_records_the_name_and_the_reason() {
    let why = Assumption::registered("test only");
    let (value, log) = record(|| Answer::Undecided(REASON).assume(7, why));
    assert_eq!(value, 7);
    let details: Vec<_> = log.details::<CoreDecision>().collect();
    assert_eq!(
        details,
        [&CoreDecision::Assumed {
            why,
            reason: REASON
        }]
    );
    assert_eq!(log.records()[0].kind, DecisionKind::Assumed);
}
