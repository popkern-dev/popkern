//! Decisions made on other threads reach the caller's scope in the
//! order a sequential run makes them (`docs/architecture/
//! decision-records.md` §5, §9).
//!
//! The tangency corpus's cylinder inscribed through a cube touches four
//! of the cube's faces along lines; with the contact classifier's ring
//! step off (`Mechanism::ClassifierRing`) the second-order reading
//! cannot tell those touches, so the face-pair stage, which runs its
//! pairs on rayon's pool, records undecided contacts from several
//! tasks. The caller's scope is on the test's own thread and the
//! boolean runs on a pool (the caller's hand-off, captured as library
//! hand-offs are); the log must be the same at one thread and at eight,
//! run after run, and the same when the boolean runs on the
//! cancellation runner's worker thread.

mod tangency_corpus_support;

use popkern_core::cancellation::{CancellationToken, DetachOutcome, run_detach_on_cancel};
use popkern_core::decision::{self, CoreDecision, DecisionLog};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::tolerance::Tolerance;
use tangency_corpus_support::cases;

const CASE: &str = "cylinder-inscribed-through-a-cube";

fn run_boolean() -> bool {
    let case = cases()
        .into_iter()
        .find(|c| c.name == CASE)
        .expect("corpus case");
    let tol = Tolerance::default();
    let (a, b) = (case.build)(tol);
    popkern_bool::boolean(case.op, a, b, tol, None).is_ok()
}

/// The boolean's log, recorded on this thread, the boolean run on a
/// pool of `threads`.
fn on_pool(threads: usize) -> DecisionLog {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("pool");
    decision::record(|| {
        let (_, log) = pool.install(|| decision::capture(run_boolean));
        decision::extend(log);
    })
    .1
}

#[test]
fn decisions_in_parallel_stages_come_back_in_sequential_order() {
    with_disabled(&[Mechanism::ClassifierRing], || {
        let serial = on_pool(1);
        let undecided = serial
            .details::<CoreDecision>()
            .filter(|d| matches!(d, CoreDecision::ContactUndecided { .. }));
        assert!(
            undecided.count() > 1,
            "the scene must decide in the face-pair stage: {:?}",
            serial.rendered()
        );
        for run in 0..10 {
            let parallel = on_pool(8);
            assert_eq!(
                parallel.comparable(),
                serial.comparable(),
                "run {run}: eight threads recorded a different log"
            );
        }
    });
}

#[test]
fn a_cancellable_operation_brings_its_decisions_back_from_its_worker() {
    with_disabled(&[Mechanism::ClassifierRing], || {
        let direct = decision::record(run_boolean).1;
        let token = CancellationToken::new();
        let (outcome, via_worker) = decision::record(|| run_detach_on_cancel(&token, run_boolean));
        assert!(matches!(outcome, DetachOutcome::Completed(_)));
        assert!(!direct.is_empty());
        assert_eq!(via_worker.comparable(), direct.comparable());
    });
}
