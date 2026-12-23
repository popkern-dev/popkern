use super::*;
use crate::decision::{self, DecisionDetail, DecisionKind};

crate::ladder! {
    /// A ladder for these tests only.
    enum ProbeRung: "probe" {
        /// The strongest.
        Exact => "exact",
        /// The next.
        Close => "close",
        /// The weakest.
        Rough => "rough",
    }
}

#[derive(Debug)]
struct Line(u32);

impl DecisionDetail for Line {
    fn site(&self) -> &'static str {
        "ProbeLine"
    }
    fn kind(&self) -> DecisionKind {
        DecisionKind::Observed
    }
    fn render(&self) -> String {
        format!("ProbeLine {}", self.0)
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Climb, serving at `serves` and falling back with a line before it.
fn climb_to(serves: ProbeRung) -> Option<ProbeRung> {
    let mut climb = Climb::new(&ProbeRung::ALL);
    while let Some(rung) = climb.next_rung() {
        decision::emit(Line(100 + rung as u32));
        if rung == serves {
            climb.served();
            return Some(rung);
        }
        climb.fell_back(Line(rung as u32));
    }
    None
}

#[test]
fn a_first_rung_that_serves_writes_nothing() {
    let (served, log) = decision::record(|| climb_to(ProbeRung::Exact));
    assert_eq!(served, Some(ProbeRung::Exact));
    assert_eq!(log.rendered(), ["ProbeLine 100"]);
    assert!(log.records().iter().all(|r| !r.discarded));
}

#[test]
fn a_climb_records_its_attempts_and_discards_what_the_declined_ones_decided() {
    let (served, log) = decision::record(|| climb_to(ProbeRung::Rough));
    assert_eq!(served, Some(ProbeRung::Rough));
    let seen: Vec<(String, bool)> = log
        .records()
        .iter()
        .map(|r| (r.render(), r.discarded))
        .collect();
    let line = |s: &str, d: bool| (s.to_string(), d);
    assert_eq!(
        seen,
        [
            line("ProbeLine 100", true),
            line("ProbeLine 0", false),
            line("ProbeLine 101", true),
            line("ProbeLine 1", false),
            line("ProbeLine 102", false),
            line(
                "Climb probe: exact declined (ProbeLine 0); close declined (ProbeLine 1); rough served",
                false
            ),
        ]
    );
    let climb = log.climbs_of("probe").next().expect("a climb");
    assert_eq!(climb.owner, "popkern-core");
    assert_eq!(climb.first_choice(), Some("exact"));
    assert_eq!(climb.served(), Some("rough"));
}

#[test]
fn an_answer_ends_the_climb_and_a_skipped_rung_is_no_attempt() {
    let ((), log) = decision::record(|| {
        let mut climb = Climb::new(&ProbeRung::ALL);
        assert_eq!(climb.next_rung(), Some(ProbeRung::Exact));
        climb.skipped("not here");
        assert_eq!(climb.next_rung(), Some(ProbeRung::Close));
        climb.answered("settled");
        assert_eq!(climb.next_rung(), None);
    });
    assert!(log.is_empty(), "{:?}", log.rendered());
}

#[test]
fn of_the_results_held_one_serves_and_the_rest_are_beaten() {
    let ((), log) = decision::record(|| {
        let mut climb = Climb::new(&ProbeRung::ALL);
        while let Some(rung) = climb.next_rung() {
            decision::emit(Line(rung as u32));
            climb.held();
        }
        climb.choose(ProbeRung::Close);
    });
    assert_eq!(
        log.rendered().last().map(String::as_str),
        Some("Climb probe: exact beaten; close served; rough beaten")
    );
    let standing: Vec<String> = log.standing().map(|r| r.render()).collect();
    assert_eq!(standing[0], "ProbeLine 1");
    assert_eq!(standing.len(), 2);
}

crate::ladder! {
    /// A ladder whose second rung is as good as its first.
    enum QuickRung: "quick probe", equal {
        /// Where it applies.
        Near => "near",
        /// Everywhere.
        Whole => "whole",
    }
}

/// A ladder of equals says so in its record, and a lone declined rung is
/// recorded where a lone answer is not.
#[test]
fn an_equal_ladder_says_so_and_a_lone_decline_is_recorded() {
    let ((), log) = decision::record(|| {
        let mut climb = Climb::new(&QuickRung::ALL);
        climb.next_rung();
        climb.declined("too far");
        climb.next_rung();
        climb.served();
        let mut climb = Climb::of(vec![ProbeRung::Exact]);
        climb.next_rung();
        climb.declined("no");
        climb.next_rung();
    });
    let seen: Vec<(String, bool)> = log.climbs().map(|c| (c.to_string(), c.equal)).collect();
    assert_eq!(
        seen,
        [
            (
                "quick probe: near declined (too far); whole served".to_string(),
                true
            ),
            ("probe: exact declined (no)".to_string(), false),
        ]
    );
}

/// An attempt left open by an early return is recorded as abandoned and
/// stops a debug build.
#[test]
#[cfg(debug_assertions)]
fn an_attempt_without_an_outcome_is_a_bug() {
    let left_open = std::panic::catch_unwind(|| {
        let mut climb = Climb::new(&ProbeRung::ALL);
        climb.next_rung();
    });
    assert!(left_open.is_err());
}

#[test]
fn a_forced_decline_passes_to_the_next_rung_and_is_restored() {
    let (served, log) = decision::record(|| {
        with_forced_decline(&[("probe", "exact")], || climb_to(ProbeRung::Exact))
    });
    assert_eq!(served, None);
    assert!(
        log.rendered()
            .last()
            .is_some_and(|l| l.starts_with("Climb probe: exact declined (forced by a test); close"))
    );
    assert_eq!(climb_to(ProbeRung::Exact), Some(ProbeRung::Exact));
}

/// Records a declined attempt made in handed-off work, and in a scope
/// opened inside it, are discarded too; a nested climb's own row goes
/// with the attempt it was made in.
#[test]
fn what_a_declined_attempt_handed_off_is_discarded_with_it() {
    let ((), log) = decision::record(|| {
        let mut climb = Climb::new(&ProbeRung::ALL);
        climb.next_rung();
        let ((), handed) = decision::capture(|| {
            climb_to(ProbeRung::Close);
        });
        decision::extend(handed);
        decision::record(|| decision::emit(Line(7)));
        climb.declined("no");
        climb.next_rung();
        climb.served();
    });
    let standing: Vec<String> = log.standing().map(|r| r.render()).collect();
    assert_eq!(standing, ["Climb probe: exact declined (no); close served"]);
}

/// A full scope gives up discarded records before standing ones.
#[test]
fn a_full_scope_evicts_discarded_records_first() {
    let ((), log) = decision::record(|| {
        let mut climb = Climb::new(&ProbeRung::ALL);
        climb.next_rung();
        for _ in 0..decision::SCOPE_CAP - 1 {
            decision::emit(Line(1));
        }
        climb.declined("no");
        climb.next_rung();
        for _ in 0..10 {
            decision::emit(Line(2));
        }
        climb.served();
    });
    assert_eq!(
        log.standing()
            .filter(|r| r.render() == "ProbeLine 2")
            .count(),
        10
    );
    assert_eq!(log.overflow(), decision::SCOPE_CAP - 1);
    assert_eq!(log.climbs().count(), 1);
}

#[test]
fn a_budget_ends_in_a_typed_error() {
    let mut budget = Budget::new(2);
    assert!(budget.spend("probe").is_ok());
    assert!(budget.spend("probe").is_ok());
    assert_eq!(budget.refused(), None);
    let end = budget.spend("probe").expect_err("spent");
    assert_eq!(budget.refused(), Some(end));
    assert_eq!(
        end,
        AttemptsExhausted {
            ladder: "probe",
            limit: 2
        }
    );
    assert_eq!(end.to_string(), "gave up after 2 attempts (probe)");
    assert_eq!(budget.spent(), 2);
}

/// A fallback emitted by no climb stops a debug build.
#[test]
#[cfg(debug_assertions)]
#[should_panic(expected = "written by the climb")]
fn a_fallback_outside_a_climb_is_a_bug() {
    #[derive(Debug)]
    struct Stray;
    impl DecisionDetail for Stray {
        fn site(&self) -> &'static str {
            "Stray"
        }
        fn kind(&self) -> DecisionKind {
            DecisionKind::FellBack {
                from: "exact",
                to: "close",
            }
        }
        fn render(&self) -> String {
            "Stray".into()
        }
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }
    }
    decision::emit(Stray);
}
