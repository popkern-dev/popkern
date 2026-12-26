//! Tangency corpus (PK-1124): operands that touch, are tangent, or meet
//! in curves that cross, under scene placements (turns, a far
//! translation, millimetre and kilometre scales), self-turns that
//! move each operand's seams and poles off and onto its contacts, and
//! for a union or common the operands swapped.
//!
//! Every run is judged against the case's closed form for its policy:
//! a served body must pass `validate_all` and measure its volume and
//! area; a non-manifold result must decline naming exactly its contact
//! points; an empty result must be empty. Placement luck is the class
//! these cases expose (the inscribed ball's intersection served EMPTY
//! with its poles on the cube's faces and right when turned), so a row
//! passes only at every placement.
//!
//! A ratchet keeps the table honest: a `Gate` row must pass everywhere,
//! and a `Target` row (the exit gate of a later stage of the tangency
//! foundations plan) must not pass everywhere unnoticed: when it does,
//! the test fails asking for it to be promoted to a gate.

mod tangency_corpus_support;

use popkern_bool::{BoolOptions, NonManifoldPolicy};
use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use tangency_corpus_support::judge::run_with_watchdog;
use tangency_corpus_support::{Case, Expect, SelfTurn, Status, apply_turn, cases, placements};

struct RowResult {
    name: String,
    status: Status,
    runs: usize,
    passed: usize,
    worst: f64,
    first_failure: Option<String>,
}

/// The runs of one row at the placements whose scale is past one
/// (`scaled`) or not. A scaled placement runs under the covariance probe,
/// which is process-wide: those runs are made alone, after the rows run
/// side by side at the others.
fn run_case(case: &Case, policy: NonManifoldPolicy, expect: &Expect, scaled: bool) -> RowResult {
    let mut row = RowResult {
        name: format!("{} [{policy:?}]", case.name),
        status: if policy == NonManifoldPolicy::General {
            case.general_status
        } else {
            case.status
        },
        runs: 0,
        passed: 0,
        worst: 0.0,
        first_failure: None,
    };
    let base = Tolerance::default();
    // Each self-turn, and for a symmetric operation the operands
    // swapped (the plan's 8.2 probe: the answer cannot depend on which
    // operand is first).
    let symmetric = matches!(
        case.op,
        popkern_bool::BoolOperation::Union | popkern_bool::BoolOperation::Intersection
    );
    let turns: Vec<(Option<&SelfTurn>, bool)> = std::iter::once((None, false))
        .chain(case.turns.iter().map(|t| (Some(t), false)))
        .chain(symmetric.then_some((None, true)))
        .collect();
    // Under the general policy the contacts the default declines with
    // are held as topology.
    let glued: Vec<Point3> = match (&case.decline, policy) {
        (Expect::NonManifold(at), NonManifoldPolicy::General) => at.clone(),
        _ => Vec::new(),
    };
    let only_place = std::env::var("TANGENCY_CORPUS_PLACE").ok();
    for (pname, place, scale) in placements() {
        if only_place.as_deref().is_some_and(|o| o != pname) || (scale > 1.0) != scaled {
            continue;
        }
        let tol = base.with_linear(base.linear() * scale.max(1.0));
        for &(turn, swapped) in &turns {
            let pair = (case.build)(base);
            let pair = match turn {
                Some(t) => apply_turn(pair, t),
                None => pair,
            };
            let pair = if swapped { (pair.1, pair.0) } else { pair };
            let options = BoolOptions {
                non_manifold: policy,
                ..BoolOptions::default()
            };
            let started = std::time::Instant::now();
            let run = || {
                // Placed under the probe: its size box holds the larger part.
                let a = pair.0.transform(&place).expect("place a");
                let b = pair.1.transform(&place).expect("place b");
                run_with_watchdog(
                    case.op,
                    a,
                    b,
                    tol,
                    options,
                    (expect.clone(), glued.clone()),
                    place,
                    scale,
                )
            };
            // A larger part reads a resolution as much coarser: the
            // covariance probe (a body has no resolution of its own, FD3).
            let verdict = if scale > 1.0 {
                popkern_core::resolution::with_scale(scale.log2().round() as i32, run)
            } else {
                run()
            };
            if std::env::var_os("TANGENCY_CORPUS_TRACE").is_some() {
                eprintln!(
                    "  {} {pname} {turn:?} swapped {swapped}: {:.0} ms {}",
                    row.name,
                    started.elapsed().as_secs_f64() * 1e3,
                    verdict.as_ref().map_or_else(|e| e.as_str(), |_| "ok")
                );
            }
            row.runs += 1;
            match verdict {
                Ok(err) => {
                    row.passed += 1;
                    row.worst = row.worst.max(err);
                }
                Err(why) => {
                    if row.first_failure.is_none() {
                        row.first_failure =
                            Some(format!("{pname} turn {turn:?} swapped {swapped}: {why}"));
                    }
                }
            }
        }
    }
    row
}

#[test]
fn tangency_corpus() {
    let mut rows = Vec::new();
    // `TANGENCY_CORPUS_CASE=<name>` runs one case: for reproducing a
    // row, not a gate (the ratchet then reports only that case).
    let only = std::env::var("TANGENCY_CORPUS_CASE").ok();
    let jobs: Vec<(Case, NonManifoldPolicy, Expect)> = cases()
        .into_iter()
        .filter(|c| only.as_deref().is_none_or(|o| o == c.name))
        .flat_map(|c| {
            let mut out = vec![(NonManifoldPolicy::Decline, c.decline.clone())];
            if let Some(g) = &c.general {
                out.push((NonManifoldPolicy::General, g.clone()));
            }
            out.into_iter()
                .map(|(p, e)| (c.clone(), p, e))
                .collect::<Vec<_>>()
        })
        .collect();
    // The rows run side by side (each boolean is independent), at most
    // eight at once, and report in the table's order.
    let width = std::thread::available_parallelism().map_or(4, |n| n.get().clamp(1, 8));
    for chunk in jobs.chunks(width) {
        let done: Vec<RowResult> = std::thread::scope(|s| {
            let handles: Vec<_> = chunk
                .iter()
                .map(|(c, p, e)| s.spawn(move || run_case(c, *p, e, false)))
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("row thread"))
                .collect()
        });
        rows.extend(done);
    }
    // The scaled placements, one run at a time (the probe's resolution is
    // process-wide), merged into their rows.
    for ((c, p, e), row) in jobs.iter().zip(rows.iter_mut()) {
        let more = run_case(c, *p, e, true);
        row.runs += more.runs;
        row.passed += more.passed;
        row.worst = row.worst.max(more.worst);
        if row.first_failure.is_none() {
            row.first_failure = more.first_failure;
        }
    }
    let mut problems = Vec::new();
    for r in &rows {
        let all = r.passed == r.runs;
        eprintln!(
            "{:<44} {:>10?} {:>3}/{:<3} worst {:.1e} {}",
            r.name,
            r.status,
            r.passed,
            r.runs,
            r.worst,
            r.first_failure.as_deref().unwrap_or("")
        );
        match (r.status, all) {
            (Status::Gate, false) => problems.push(format!(
                "gate {} failed: {}",
                r.name,
                r.first_failure.as_deref().unwrap_or("")
            )),
            (Status::Target(stage), true) => problems.push(format!(
                "target {} ({stage}) now passes everywhere: promote it to a gate",
                r.name
            )),
            _ => {}
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}
