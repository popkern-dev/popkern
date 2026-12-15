//! Structural test: every thread hand-off in library code is a reviewed
//! decision about decision records (`decision_handoffs.txt`,
//! `docs/architecture/decision-records.md` §5).
//!
//! A decision emitted on a thread other than the caller's reaches the
//! caller's scope only through `decision::capture` and `extend`. The
//! debug-build check catches a rayon task that forgot to capture; a std
//! thread cannot be told from a caller that opened no scope, so every
//! hand-off is listed with its count and verdict, and a new one fails
//! here until someone decides.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// Library sources under `crates/*/src`, test files and in-file test
/// modules and comments removed.
fn library_sources(root: &Path) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let mut stack = vec![root.join("crates")];
    while let Some(dir) = stack.pop() {
        let Ok(entries) = std::fs::read_dir(&dir) else {
            continue;
        };
        for e in entries.flatten() {
            let p = e.path();
            let rel = p
                .strip_prefix(root)
                .expect("under root")
                .to_string_lossy()
                .replace('\\', "/");
            if p.is_dir() {
                let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                if !matches!(name, "tests" | "benches" | "examples" | "target") {
                    stack.push(p);
                }
                continue;
            }
            if !rel.ends_with(".rs")
                || !rel.contains("/src/")
                || rel.ends_with("_tests.rs")
                || rel.ends_with("/tests.rs")
            {
                continue;
            }
            let Ok(text) = std::fs::read_to_string(&p) else {
                continue;
            };
            out.push((rel, strip(&text)));
        }
    }
    out.sort();
    out
}

/// The text before an in-file `#[cfg(test)] mod tests`, without `//`
/// comments.
fn strip(text: &str) -> String {
    let body = match text.find("#[cfg(test)]\nmod tests {") {
        Some(i) => &text[..i],
        None => text,
    };
    body.lines()
        .map(|l| match l.find("//") {
            Some(i) => &l[..i],
            None => l,
        })
        .collect::<Vec<_>>()
        .join("\n")
}

const RAYON: [&str; 6] = [
    "par_iter(",
    "par_iter_mut(",
    "into_par_iter(",
    "par_chunks(",
    "par_chunks_mut(",
    "par_bridge(",
];
const OTHER: [&str; 5] = [
    "rayon::join(",
    "rayon::scope(",
    "thread::spawn(",
    "thread::scope(",
    "thread::Builder::new(",
];

/// How many hand-offs `text` holds.
fn count(text: &str) -> usize {
    let mut n = 0;
    for p in RAYON {
        // `par_iter(` also matches inside `into_par_iter(`.
        n += text
            .match_indices(p)
            .filter(|(i, _)| {
                let before = &text[..*i];
                !(p == "par_iter(" && before.ends_with("into_"))
            })
            .count();
    }
    for p in OTHER {
        n += text.matches(p).count();
    }
    n
}

struct Entry {
    count: usize,
    verdict: String,
    reason: String,
}

fn listed(root: &Path) -> BTreeMap<String, Entry> {
    let text = std::fs::read_to_string(root.join("tools/structural-tests/decision_handoffs.txt"))
        .expect("decision_handoffs.txt");
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut parts = line.splitn(4, ' ');
        let (Some(path), Some(n), Some(verdict)) = (parts.next(), parts.next(), parts.next())
        else {
            panic!("decision_handoffs.txt: malformed line `{line}`");
        };
        out.insert(
            path.to_string(),
            Entry {
                count: n.parse().expect("count"),
                verdict: verdict.to_string(),
                reason: parts.next().unwrap_or("").to_string(),
            },
        );
    }
    out
}

#[test]
fn every_thread_hand_off_is_listed_with_its_verdict() {
    let root = workspace_root();
    let list = listed(&root);
    let sources = library_sources(&root);
    let mut seen = Vec::new();
    for (file, text) in &sources {
        let n = count(text);
        if n == 0 {
            continue;
        }
        seen.push(file.clone());
        let Some(entry) = list.get(file) else {
            panic!(
                "{file}: {n} thread hand-off(s) not in decision_handoffs.txt: run the work in \
                 decision::capture and extend the log (verdict `captures`), or record why it \
                 makes no decision (`emits-nothing`)"
            );
        };
        assert_eq!(
            entry.count, n,
            "{file}: {n} hand-offs, decision_handoffs.txt says {}: review the new ones",
            entry.count
        );
        assert!(
            !entry.reason.trim().is_empty(),
            "{file}: a verdict needs its reason"
        );
        match entry.verdict.as_str() {
            "captures" => assert!(
                text.contains("decision::capture("),
                "{file} is listed `captures` but never calls decision::capture"
            ),
            "emits-nothing" => {}
            other => panic!("{file}: unknown verdict `{other}`"),
        }
    }
    for file in list.keys() {
        assert!(
            seen.contains(file),
            "decision_handoffs.txt lists {file}, which has no hand-off: remove the line"
        );
    }
}

/// The counter sees each form, and not inside comments (a negative
/// control on the scan: an empty count would pass vacuously).
#[test]
fn the_hand_off_count_sees_each_form() {
    let text = strip(
        "fn f() {\n    xs.par_iter().map(g);\n    (0..n).into_par_iter();\n    \
         std::thread::spawn(|| ());\n    rayon::join(a, b);\n    // xs.par_iter()\n}\n",
    );
    assert_eq!(count(&text), 4);
}
