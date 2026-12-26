//! Replays one generated-corpus scene from its descriptor (PK-1227): the
//! command every failure prints. Without `CORPUS_SCENE` it replays
//! nothing and passes.
//!
//!   CORPUS_SCENE='<json>' cargo test -p popkern-examples --test generated_corpus_replay -- --nocapture
//!
//! `CORPUS_TRIAGE=1` judges without the determinism reruns and the mesh
//! volume, for iteration replays (a commit's gate replays in full);
//! `CORPUS_OCC=1` adds the OCC oracle where the full tier samples it.
//! `CORPUS_DISABLE=<Mechanism,..>` runs the scene with those mechanisms
//! off (`popkern_core::mechanism`, names as `Mechanism::name`): the
//! negative controls' census (foundations plan W6.4).
//! `CORPUS_SCALE_EXP=<k>` runs the scene scaled by 2^k, the kernel's
//! resolution with it (`popkern_core::resolution::with_scale`): exact in
//! floating point, so a decision that differs from the unscaled run's is
//! a length constant not read from the resolution (the scale-covariance
//! probe, docs/architecture/fixed-resolution.md S2).
//! `CORPUS_SIZE_EXP=<k>` scales the scene alone by 2^k, the resolution
//! fixed: the corpus at another physical size (k = -7 turns its unit
//! scenes into the 8-80 mm parts scripts make, FD3 S8).
//! `CORPUS_COST=<file>` writes each step's begin and end, the booleans
//! apart from the judge's own work (`generated_corpus/cost.rs`).
//! `CORPUS_DECISIONS=<file>` writes every decision the scene made
//! (`popkern_core::decision`, one scope over its check and judge), one
//! JSON object a line: `site`, `kind` (`from`, `to` for a fallback),
//! `line` (the shadow line). `tools/decision-log-diff.py` compares two
//! runs' files by site and kind.
//!
//! `CORPUS_CHECKS=<file>` appends the check report each result carries
//! (`generated_corpus::checks`), one JSON object a line: the op, whether
//! it served, whether a current report was kept, its profile, failed,
//! skipped and unmeasured checks and its defects by kind.
//!
//! `CORPUS_DUMP=<file>` (test `dump`) writes the full tier's scenes, one
//! descriptor a line, every feasible cell of every kind pair in the
//! tier's order (`CORPUS_SEED`, `CORPUS_RANDOM` as the tier reads them):
//! the tier replayed scene by scene in separate processes, each under
//! its own time bound (PK-1269), regenerated from today's generator
//! (PK-1227). `CORPUS_DUMP_CELLS=<name,name,..>` (names as `PxY-D`)
//! writes only those cells, so the dump can be split across processes.

#[path = "generated_corpus/mod.rs"]
mod generated_corpus;

use generated_corpus::judge::{judge, judge_triage, judge_with};
use generated_corpus::scene::Scene;

#[test]
fn replay() {
    let Ok(text) = std::env::var("CORPUS_SCENE") else {
        return;
    };
    let scene: Scene = serde_json::from_str(&text).expect("a scene descriptor");
    let exponent: i32 = std::env::var("CORPUS_SCALE_EXP")
        .ok()
        .map(|v| v.parse().expect("CORPUS_SCALE_EXP: an integer exponent"))
        .unwrap_or(0);
    let size: i32 = std::env::var("CORPUS_SIZE_EXP")
        .ok()
        .map(|v| v.parse().expect("CORPUS_SIZE_EXP: an integer exponent"))
        .unwrap_or(0);
    let scene = scene.scaled_by_power_of_two(exponent + size);
    let probe = exponent.max(scene.box_exponent());
    let scene = scene.read_at(exponent, probe);
    // On a worker: from outside the pool every parallel step hands over to
    // it and waits, a tenth of a one-thread scene's time.
    popkern_core::resolution::with_scale(probe, || rayon::scope(|_| replay_scene(&scene)));
}

fn replay_scene(scene: &Scene) {
    let scene = scene.clone();
    // One scope over everything the scene runs, its independent check
    // included, so its decisions are its shadow file's lines.
    let recording = popkern_core::decision::Recording::start();
    // A stored scene the generator drew before a fix may no longer meet
    // its independent check: its expectations are void, not the kernel's.
    let checked = generated_corpus::cost::step("judge placement", || {
        generated_corpus::scene_check::check(&scene)
    });
    if let Err(reject) = checked {
        eprintln!("scene {reject:?}: the descriptor fails its independent check");
        if let Ok(path) = std::env::var("CORPUS_DECISIONS") {
            write_decisions(std::path::Path::new(&path), &recording.finish());
        }
        panic!("an invalid scene");
    }
    let disabled: Vec<popkern_core::mechanism::Mechanism> = std::env::var("CORPUS_DISABLE")
        .map(|v| {
            v.split(',')
                .filter(|n| !n.is_empty())
                .map(|n| {
                    popkern_core::mechanism::Mechanism::from_name(n)
                        .unwrap_or_else(|| panic!("no mechanism named {n}"))
                })
                .collect()
        })
        .unwrap_or_default();
    let verdict = popkern_core::mechanism::with_disabled(&disabled, || {
        if std::env::var("CORPUS_TRIAGE").is_ok_and(|v| v == "1") {
            judge_triage(&scene)
        } else if std::env::var("CORPUS_OCC").is_ok_and(|v| v == "1") {
            judge_with(&scene, generated_corpus::cells::occ_sampled(&scene))
        } else {
            judge(&scene)
        }
    });
    let decisions = recording.finish();
    if let Ok(path) = std::env::var("CORPUS_DECISIONS") {
        write_decisions(std::path::Path::new(&path), &decisions);
    }
    for f in &verdict.failures {
        eprintln!("{} {:?}: {}", f.oracle, f.op, f.detail);
    }
    assert!(
        verdict.failures.is_empty(),
        "{} oracle failures",
        verdict.failures.len()
    );
}

/// The scene's decisions as JSON lines (site, kind, line).
fn write_decisions(path: &std::path::Path, log: &popkern_core::decision::DecisionLog) {
    use popkern_core::decision::DecisionKind;
    let mut out = String::new();
    for r in log.records() {
        let mut row = serde_json::json!({ "site": r.site, "line": r.render() });
        if r.discarded {
            row["discarded"] = true.into();
        }
        let kind = match r.kind {
            DecisionKind::Resolved => "Resolved",
            DecisionKind::Declined => "Declined",
            DecisionKind::FellBack { from, to } => {
                row["from"] = from.into();
                row["to"] = to.into();
                "FellBack"
            }
            DecisionKind::Climbed => "Climbed",
            DecisionKind::Capped => "Capped",
            DecisionKind::Terminated => "Terminated",
            DecisionKind::Undecided => "Undecided",
            DecisionKind::Assumed => "Assumed",
            DecisionKind::Observed => "Observed",
        };
        row["kind"] = kind.into();
        out.push_str(&row.to_string());
        out.push('\n');
    }
    std::fs::write(path, out).expect("the decisions file");
}

#[test]
fn dump() {
    use std::io::Write as _;
    let Ok(path) = std::env::var("CORPUS_DUMP") else {
        return;
    };
    let mut out = std::fs::File::create(&path).expect("the dump file");
    let only: Option<Vec<String>> = std::env::var("CORPUS_DUMP_CELLS")
        .ok()
        .map(|v| v.split(',').map(str::to_owned).collect());
    let (seed, random) = (
        generated_corpus::report::seed(),
        generated_corpus::report::random_count(300),
    );
    // The full tier's pair order (`generated_corpus_full.rs`).
    use generated_corpus::operand::Kind::*;
    let kinds = [P, Y, C, F, S, T, R, Q, B, W, L, G];
    let mut panicked = Vec::new();
    for (i, &a) in kinds.iter().enumerate() {
        for &b in &kinds[i..] {
            for cell in generated_corpus::report::pair_cells(a, b) {
                if !generated_corpus::feasible::FEASIBLE.contains(&cell.name().as_str())
                    || only.as_ref().is_some_and(|o| !o.contains(&cell.name()))
                {
                    continue;
                }
                let mut run = generated_corpus::cells::CellRun::default();
                for (scene, _) in
                    generated_corpus::cells::cell_scenes(cell, seed, random, false, &mut run)
                {
                    let line = serde_json::to_string(&scene).expect("a descriptor");
                    writeln!(out, "{line}").expect("the dump file");
                }
                if run.panicked > 0 {
                    panicked.push(format!("{}: {}", cell.name(), run.panicked));
                }
            }
        }
    }
    assert!(
        panicked.is_empty(),
        "draws panicked, their scenes missing: {panicked:?}"
    );
}

/// The bucketed side test answers as the ray cast over every triangle
/// does, about each kind of operand it is asked of.
#[test]
fn a_bucketed_mesh_side_reads_as_the_ray_cast() {
    use generated_corpus::mesh_side::{MeshSide, inside};
    use generated_corpus::operand::{Kind, operand};
    use popkern_core::geometry::Point3;
    for kind in [Kind::P, Kind::C, Kind::S, Kind::T, Kind::Q] {
        let op = operand(kind, 1);
        let side = MeshSide::new(&op.mesh);
        let (lo, hi) = generated_corpus::distance::mesh_box(&op.mesh);
        let mut rng = generated_corpus::rng::Rng::new(1, 1, 1);
        let mut held = 0;
        for _ in 0..400 {
            let [x, y, z] = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)]
                .map(|(a, b)| rng.range(a - 0.1 * (b - a), b + 0.1 * (b - a)));
            let p = Point3::new(x, y, z);
            let within = side.inside(p);
            assert_eq!(within, inside(&op.mesh, p), "{kind:?} {p:?}");
            held += usize::from(within);
        }
        assert!(held > 20 && held < 380, "{kind:?}: {held} of 400 inside");
    }
}
