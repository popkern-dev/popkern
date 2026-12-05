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
    // A stored scene the generator drew before a fix may no longer meet
    // its independent check: its expectations are void, not the kernel's.
    if let Err(reject) = generated_corpus::scene_check::check(&scene) {
        eprintln!("scene {reject:?}: the descriptor fails its independent check");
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
    for f in &verdict.failures {
        eprintln!("{} {:?}: {}", f.oracle, f.op, f.detail);
    }
    assert!(
        verdict.failures.is_empty(),
        "{} oracle failures",
        verdict.failures.len()
    );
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
            }
        }
    }
}
