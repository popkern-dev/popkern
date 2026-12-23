use super::*;
use crate::geometry::intersection::contact_classify::{ContactUndecidedReason, RingReading};

/// A detail for these tests only.
#[derive(Debug, Clone, PartialEq)]
enum Probe {
    Settled(u32),
    Looked(u32),
}

impl DecisionDetail for Probe {
    fn site(&self) -> &'static str {
        match self {
            Self::Settled(_) => "ProbeSettled",
            Self::Looked(_) => "ProbeLooked",
        }
    }
    fn kind(&self) -> DecisionKind {
        match self {
            Self::Settled(_) => DecisionKind::Resolved,
            Self::Looked(_) => DecisionKind::Observed,
        }
    }
    fn render(&self) -> String {
        match self {
            Self::Settled(n) => format!("ProbeSettled {n}"),
            Self::Looked(n) => format!("ProbeLooked {n}"),
        }
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

fn values(log: &DecisionLog) -> Vec<Probe> {
    log.details::<Probe>().cloned().collect()
}

#[test]
fn a_scope_collects_what_ran_inside_it_in_order() {
    emit(Probe::Settled(0)); // no scope: nobody listening, nothing counted
    let ((), log) = record(|| {
        emit(Probe::Settled(1));
        emit(Probe::Looked(2));
    });
    assert_eq!(values(&log), vec![Probe::Settled(1), Probe::Looked(2)]);
    assert_eq!(log.by_site("ProbeSettled").count(), 1);
    assert_eq!(log.by_site("ProbeLooked").count(), 1);
    assert_eq!(log.rendered(), vec!["ProbeSettled 1", "ProbeLooked 2"]);
}

#[test]
fn a_record_scope_passes_its_records_to_the_scope_around_it() {
    let (inner, outer) = record(|| {
        emit(Probe::Settled(1));
        let ((), inner) = record(|| emit(Probe::Looked(2)));
        emit(Probe::Settled(3));
        inner
    });
    assert_eq!(values(&inner), vec![Probe::Looked(2)]);
    assert_eq!(
        values(&outer),
        vec![Probe::Settled(1), Probe::Looked(2), Probe::Settled(3)]
    );
}

#[test]
fn a_capture_scope_appends_nowhere_until_extended() {
    let ((), outer) = record(|| {
        let ((), captured) = capture(|| emit(Probe::Settled(1)));
        emit(Probe::Looked(2));
        extend(captured);
    });
    assert_eq!(values(&outer), vec![Probe::Looked(2), Probe::Settled(1)]);
}

#[cfg(feature = "parallel")]
#[test]
fn parallel_tasks_captured_and_extended_keep_input_order() {
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .expect("pool");
    let ((), log) = record(|| {
        let logs: Vec<DecisionLog> = pool.install(|| {
            (0..200u32)
                .into_par_iter()
                .map(|i| capture(|| emit(Probe::Looked(i))).1)
                .collect()
        });
        for l in logs {
            extend(l);
        }
    });
    let expect: Vec<Probe> = (0..200).map(Probe::Looked).collect();
    assert_eq!(values(&log), expect);
}

#[cfg(feature = "parallel")]
#[test]
fn an_emission_on_a_worker_with_no_scope_is_caught() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .expect("pool");
    let before = unscoped_count();
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        record(|| pool.install(|| rayon::join(|| emit(Probe::Settled(9)), || ())))
    }));
    assert!(unscoped_count() > before);
    // The test profile has debug assertions: the forgotten capture panics.
    assert!(outcome.is_err() == cfg!(debug_assertions));
}

#[test]
fn a_panic_inside_a_scope_leaves_no_scope_open() {
    let outcome = std::panic::catch_unwind(|| {
        record(|| {
            emit(Probe::Settled(1));
            panic!("boom");
        })
    });
    assert!(outcome.is_err());
    let ((), log) = record(|| emit(Probe::Looked(2)));
    assert_eq!(values(&log), vec![Probe::Looked(2)]);
    assert_eq!(super::scope::open_scopes(), 0);
}

#[test]
fn a_scope_past_its_cap_counts_and_closes_with_one_capped_record() {
    let ((), log) = record(|| {
        for i in 0..(SCOPE_CAP as u32 + 1) {
            emit(Probe::Looked(i));
        }
    });
    assert_eq!(log.len(), SCOPE_CAP + 1);
    assert_eq!(log.overflow(), 1);
    let last = log.records().last().expect("capped record");
    assert_eq!(last.kind, DecisionKind::Capped);
    assert_eq!(
        last.detail_as::<CoreDecision>(),
        Some(&CoreDecision::ScopeCapped {
            site: "ProbeLooked",
            dropped: 1
        })
    );
}

#[test]
fn logs_compare_by_site_kind_and_line() {
    let a = record(|| emit(Probe::Settled(1))).1;
    let b = record(|| emit(Probe::Settled(1))).1;
    let c = record(|| emit(Probe::Settled(2))).1;
    assert_eq!(a, b);
    assert_ne!(a, c);
    assert_eq!(DecisionLog::default(), record(|| ()).1);
}

/// Each core site's line is the text `trace::undecided` wrote before
/// decision records existed: `Undecided <name> <detail>`.
#[test]
fn core_sites_render_their_lines_unchanged() {
    let old = |name: &str, detail: &str| format!("Undecided {name} {detail}");
    let (fins, station) = (vec![0usize, 2], 0.25);
    let stations = vec![(0.0, vec![0usize, 1, 2]), (0.5, vec![0, 2, 1])];
    let cases = [
        (
            CoreDecision::RadialOrderAmbiguous {
                fins: fins.clone(),
                station,
            },
            old(
                "RadialOrderDecline::Ambiguous",
                &format!("fins {fins:?} at {station}"),
            ),
        ),
        (
            CoreDecision::RadialOrderInconsistent {
                stations: stations.clone(),
            },
            old("RadialOrderDecline::Inconsistent", &format!("{stations:?}")),
        ),
        (
            CoreDecision::RingCrossingUndecided { pair: (3, 4) },
            old("BoundedRingCrossing::Undecided", "pair 3 4"),
        ),
        (
            CoreDecision::ContactUndecided {
                reason: ContactUndecidedReason::RingNotConverged,
            },
            old(
                "SurfaceContactKind::Undecided",
                "a ring height did not converge",
            ),
        ),
    ];
    for (detail, line) in cases {
        assert_eq!(detail.kind(), DecisionKind::Undecided);
        assert_eq!(detail.render(), line);
    }
}

#[test]
fn a_recording_reads_what_ran_since_its_last_take_and_passes_the_rest_up() {
    let ((), outer) = record(|| {
        let mut recording = Recording::start();
        emit(Probe::Settled(1));
        assert_eq!(values(&recording.log()), vec![Probe::Settled(1)]);
        assert_eq!(values(&recording.take()), vec![Probe::Settled(1)]);
        emit(Probe::Looked(2));
        assert_eq!(values(&recording.take()), vec![Probe::Looked(2)]);
        emit(Probe::Settled(3));
        drop(recording);
        emit(Probe::Looked(4));
    });
    // Taken records were the recording's; what it still held when it
    // closed passed up, as a `record` scope's do.
    assert_eq!(values(&outer), vec![Probe::Settled(3), Probe::Looked(4)]);
    assert_eq!(super::scope::open_scopes(), 0);
}

/// Popkern run on a caller's own pool with nobody recording is not a
/// forgotten capture: no scope is open anywhere, so nothing is caught.
/// (Tested on the rule itself: the open-scope count is process-wide and
/// other tests in this process open scopes.)
#[test]
fn an_emission_on_a_worker_with_nobody_listening_is_not_caught() {
    use super::scope::forgotten_capture;
    assert!(!forgotten_capture(true, 0));
    assert!(forgotten_capture(true, 1));
    assert!(!forgotten_capture(false, 3));
}

#[test]
fn a_finished_recording_returns_its_log_and_passes_it_up_as_record_does() {
    let ((), outer) = record(|| {
        let recording = Recording::start();
        emit(Probe::Settled(1));
        emit(Probe::Looked(2));
        let log = recording.finish();
        assert_eq!(values(&log), vec![Probe::Settled(1), Probe::Looked(2)]);
        emit(Probe::Settled(3));
    });
    assert_eq!(
        values(&outer),
        vec![Probe::Settled(1), Probe::Looked(2), Probe::Settled(3)]
    );
    assert_eq!(super::scope::open_scopes(), 0);
}

/// The contact classifier's undecided reasons, typed, render the text
/// the classifier wrote when they were strings (PK-1438).
#[test]
fn contact_undecided_reasons_render_their_old_text() {
    let (rho, outer, inner) = (
        6.25e-2,
        RingReading {
            sign_changes: 0,
            zero_arcs: 0,
            one_sign: Some(1),
        },
        RingReading {
            sign_changes: 0,
            zero_arcs: 2,
            one_sign: Some(1),
        },
    );
    let (changes, zero_runs) = (3usize, 1usize);
    let cases = [
        (
            ContactUndecidedReason::RingStepOff,
            "second order cannot tell (the ring step is off)".to_string(),
        ),
        (
            ContactUndecidedReason::RingNotConverged,
            "a ring height did not converge".to_string(),
        ),
        (
            ContactUndecidedReason::RingsDisagree {
                radius: rho,
                outer,
                inner,
            },
            format!(
                "the ring at {rho:.3e} reads {:?}, at half that {:?}",
                (0usize, 0usize, Some(1i8)),
                (0usize, 2usize, Some(1i8))
            ),
        ),
        (
            ContactUndecidedReason::RingPatternUnread {
                sign_changes: changes,
                zero_arcs: zero_runs,
            },
            format!("the ring's gap changes sign {changes} times over {zero_runs} zero arcs"),
        ),
    ];
    for (reason, old) in cases {
        assert_eq!(reason.to_string(), old);
    }
}
