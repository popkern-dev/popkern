//! Negative controls of the tangency foundations' mechanisms (design
//! §8.1; foundations plan W6.4): each mechanism turned off through its
//! typed switch (`popkern_core::mechanism::with_disabled`) fails the
//! corpus cases it exists for, judged as the tangency corpus judges
//! them, and serves them with it on. A control that passed with its
//! mechanism off would show the corpus does not depend on it.
//!
//! Each case runs at the identity placement under the declining policy,
//! and the general one where the case has its own answer there. The
//! tier census (the tier sample replayed with each mechanism off,
//! `CORPUS_DISABLE`) is recorded in the design's W6 log.

mod tangency_corpus_support;

use popkern_bool::{BoolOptions, NonManifoldPolicy};
use popkern_core::geometry::Point3;
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::tolerance::Tolerance;
use tangency_corpus_support::judge::run_with_watchdog;
use tangency_corpus_support::{Expect, SelfTurn, apply_turn, cases};

/// Each mechanism and corpus cases it serves (the probe of every case
/// with each mechanism off, W6.4). The record meetings, the contact
/// sides and tangent records to contacts serve no corpus case alone at
/// identity: their controls stand beside their own acceptance tests
/// (`meetings_tests.rs`, `operation_contact_sides_tests.rs`,
/// `tangent_records_beside_crossings.rs`), the coincident glue's also
/// in `zero_thickness.rs`, the analytic torus intersection's and the
/// complex's primacy in `torus_ssi_acceptance.rs`.
const CONTROLS: &[(Mechanism, &[&str])] = &[
    (Mechanism::RecordMeetings, &["villarceau-half-torus"]),
    (
        Mechanism::ContactCandidates,
        &[
            "inscribed-ball-cut",
            "ball-resting-union",
            "ball-on-a-face-inside-one-shell",
        ],
    ),
    // Touches on a ball's pole read their curvature there without the
    // ring (the form across the pole, PK-1397), so a ball's rows no longer
    // show it, and a rod lying along a cube's faces touches them on tangent
    // records that carry every point of the touch; a cone's tip in a ball
    // shows it.
    (Mechanism::ClassifierRing, &["ice-cream-cone"]),
    (
        Mechanism::CoincidentGlueBeforeContacts,
        &[
            "villarceau-half-torus",
            "ball-resting-on-an-edge-union",
            "ball-on-an-edge-inside-one-shell",
        ],
    ),
];

/// Cases whose own run fails with every mechanism on (corpus rows
/// demoted to a target, FD3 S3): no control can be read from them. Each
/// must still fail; one that passes is promoted back to its control.
const KNOWN_GAPS: &[(&str, &str)] = &[(
    "ball-resting-on-an-edge-union",
    "PK-1428: the union of a ball resting on a box edge at the 1e-8 resolution",
)];

/// Every run of `name` (the identity placement, unturned and at each
/// of its self-turns, each policy it answers): `Ok` or the first
/// failure.
fn run(name: &str) -> Result<(), String> {
    let case = cases()
        .into_iter()
        .find(|c| c.name == name)
        .ok_or_else(|| format!("no corpus case {name}"))?;
    let tol = Tolerance::default();
    let mut runs = vec![(NonManifoldPolicy::Decline, case.decline.clone(), Vec::new())];
    if let Some(general) = &case.general {
        let glued: Vec<Point3> = match &case.decline {
            Expect::NonManifold(at) => at.clone(),
            _ => Vec::new(),
        };
        runs.push((NonManifoldPolicy::General, general.clone(), glued));
    }
    let turns: Vec<Option<&SelfTurn>> = std::iter::once(None)
        .chain(case.turns.iter().map(Some))
        .collect();
    for (policy, expect, glued) in runs {
        for &turn in &turns {
            let pair = (case.build)(tol);
            let (a, b) = match turn {
                Some(t) => apply_turn(pair, t),
                None => pair,
            };
            let options = BoolOptions {
                non_manifold: policy,
                ..BoolOptions::default()
            };
            let identity = popkern_core::geometry::Transform3::identity();
            let judged = (expect.clone(), glued.clone());
            run_with_watchdog(case.op, a, b, tol, options, judged, identity, 1.0)
                .map_err(|why| format!("{name} [{policy:?}] turn {turn:?}: {why}"))?;
        }
    }
    Ok(())
}

#[test]
fn every_mechanism_fails_its_cases_when_off() {
    let mut problems = Vec::new();
    for &(mechanism, names) in CONTROLS {
        for &name in names {
            if let Some((_, gap)) = KNOWN_GAPS.iter().find(|(n, _)| *n == name) {
                if run(name).is_ok() {
                    problems.push(format!(
                        "{name} passes: promote it from the known gap {gap}"
                    ));
                }
                continue;
            }
            if let Err(why) = run(name) {
                problems.push(format!("{mechanism:?} on: {why}"));
            }
            if with_disabled(&[mechanism], || run(name)).is_ok() {
                problems.push(format!("{mechanism:?} off: {name} still passes"));
            }
        }
    }
    assert!(problems.is_empty(), "{problems:#?}");
}
