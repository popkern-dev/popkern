//! Structural test: a boolean changes the links of a finished body through
//! core's operators, which check what they change.
//!
//! A repair that writes a link itself (which edge a side is on, what comes
//! next round a loop) can leave a body that closes on paper only. The places
//! in popkern-bool that still do are counted by file in
//! `link_writes_baseline.txt`. A count only falls, and a file whose count
//! has fallen is lowered there in the same change.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Core's writers of one link or one entity (`topology/entity_writes.rs`).
const WRITERS: [&str; 21] = [
    "take_vertex",
    "take_edge",
    "take_loop",
    "take_face",
    "take_shell",
    "take_region",
    "set_fin_next",
    "set_fin_prev",
    "set_fin_edge",
    "set_fin_loop",
    "set_fin_mate",
    "clear_fin_mate",
    "set_loop_start",
    "set_loop_face",
    "set_vertex_outgoing",
    "set_edge_fin",
    "set_face_outer_loop",
    "set_face_inner_loops",
    "add_face_inner_loop",
    "retain_face_inner_loops",
    "remove_half_edge_reanchored",
];

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).expect("readable directory") {
        let path = entry.expect("entry").path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "rs") {
            out.push(path);
        }
    }
}

/// How many times the library part of `text` calls a writer.
fn writes(text: &str) -> usize {
    let text = text.split("#[cfg(test)]\nmod tests {").next().unwrap_or("");
    text.lines()
        .filter(|l| !l.trim_start().starts_with("//"))
        .map(|l| {
            WRITERS
                .iter()
                .map(|w| l.matches(&format!(".{w}(")).count())
                .sum::<usize>()
        })
        .sum()
}

fn counted() -> BTreeMap<String, usize> {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates/popkern-bool/src");
    let src = src.canonicalize().expect("popkern-bool");
    let mut files = Vec::new();
    rust_files(&src, &mut files);
    files
        .iter()
        .filter(|f| !f.to_string_lossy().contains("tests"))
        .filter_map(|f| {
            let n = writes(&std::fs::read_to_string(f).expect("source"));
            let name = f.strip_prefix(&src).expect("inside").display().to_string();
            (n > 0).then_some((name, n))
        })
        .collect()
}

#[test]
fn a_finished_body_is_changed_through_operators() {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("link_writes_baseline.txt");
    let allowed: BTreeMap<String, usize> = std::fs::read_to_string(file)
        .expect("link_writes_baseline.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let mut words = l.splitn(3, ' ');
            let name = words.next().unwrap_or("").to_string();
            let count = words.next().and_then(|n| n.parse().ok()).expect("a count");
            let why = words.next().unwrap_or("").trim();
            assert!(!why.is_empty(), "a row without a reason: {l}");
            (name, count)
        })
        .collect();
    let found = counted();
    let mut wrong = Vec::new();
    for name in found.keys().chain(allowed.keys()) {
        let (now, was) = (found.get(name), allowed.get(name));
        if now != was {
            wrong.push(format!(
                "{name}: {} direct link writes, {} listed",
                now.unwrap_or(&0),
                was.unwrap_or(&0)
            ));
        }
    }
    wrong.dedup();
    assert!(
        wrong.is_empty(),
        "use an operator of popkern-core, or lower the listed count:\n{}",
        wrong.join("\n")
    );
}

#[test]
fn a_direct_write_is_counted() {
    let text = "fn f(b: &mut BRep) {\n    // b.take_edge(e)\n    b.take_edge(e);\n    b.kef(e);\n}\n#[cfg(test)]\nmod tests {\n b.take_edge(e); }";
    assert_eq!(writes(text), 1);
}
