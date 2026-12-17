//! Structural rule: every kernel entry point keeps a check report on the
//! bodies it returns (`docs/architecture/check-reports.md` §7.2, FD2 S3).
//!
//! Every `pub fn` of the operation crates (and core's constructors)
//! whose return type holds a body (a `BRep`, or a type implementing
//! `CarriesBodies`) is listed in `check_entry_points.txt`: wrapped, its
//! whole body the `kept_report!` macro (so every return path keeps the
//! report), or excluded with its reason. A new entry point needs a row;
//! a row naming nothing fails.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

const CRATES: [&str; 9] = [
    "popkern-bool",
    "popkern-blend",
    "popkern-draft",
    "popkern-shell",
    "popkern-sweep",
    "popkern-fastener",
    "popkern-hinge",
    "popkern-sketch",
    "popkern-io",
];
const CORE_CONSTRUCTORS: &str = "popkern-core/src/constructors";

fn crates_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../crates")
        .canonicalize()
        .expect("crates dir")
}

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "rs")
            && !path.to_string_lossy().contains("test")
        {
            out.push(path);
        }
    }
}

/// `text` with `//` comments removed.
fn code(text: &str) -> String {
    text.lines()
        .map(|l| l.split("//").next().unwrap_or(""))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Types implementing `CarriesBodies` in `text`.
fn carriers(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (i, _) in text.match_indices("CarriesBodies for ") {
        let rest = &text[i + "CarriesBodies for ".len()..];
        let name: String = rest
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        if !name.is_empty() {
            out.push(name);
        }
    }
    out
}

/// Each `pub fn` with a body in `text`: its name, whether its return
/// type names one of `bodies`, and whether its body is `kept_report!`.
fn functions(text: &str, bodies: &BTreeSet<String>) -> Vec<(String, bool, bool)> {
    let mut out = Vec::new();
    let mut at = 0;
    while let Some(i) = text[at..].find("pub fn ") {
        let start = at + i;
        at = start + 7;
        let line_start = text[..start].rfind('\n').map_or(0, |n| n + 1);
        if !text[line_start..start].trim().is_empty() {
            continue;
        }
        let rest = &text[start + 7..];
        let name: String = rest
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        let (Some(brace), semicolon) = (rest.find('{'), rest.find(';')) else {
            continue;
        };
        if semicolon.is_some_and(|s| s < brace) {
            continue;
        }
        let signature = &rest[..brace];
        let returns = signature.rsplit("->").next().unwrap_or("");
        let holds_body = signature.contains("->")
            && returns
                .split(|c: char| !(c.is_alphanumeric() || c == '_'))
                .any(|word| bodies.contains(word));
        let body = rest[brace + 1..].trim_start();
        let wrapped = body.starts_with("popkern_core::kept_report!(")
            || body.starts_with("crate::kept_report!(");
        out.push((name, holds_body, wrapped));
    }
    out
}

struct Listed {
    wrapped: BTreeSet<(String, String)>,
    excluded: BTreeSet<(String, String)>,
}

fn listed(text: &str) -> Listed {
    let mut wrapped = BTreeSet::new();
    let mut excluded = BTreeSet::new();
    for line in text.lines().map(str::trim) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let words: Vec<&str> = line.split_whitespace().collect();
        match words.as_slice() {
            ["excluded", path, name, reason @ ..] => {
                assert!(!reason.is_empty(), "an exclusion needs its reason: {line}");
                excluded.insert((path.to_string(), name.to_string()));
            }
            [path, name] => {
                wrapped.insert((path.to_string(), name.to_string()));
            }
            _ => panic!("unreadable row: {line}"),
        }
    }
    Listed { wrapped, excluded }
}

#[test]
fn every_body_returning_entry_point_keeps_its_report() {
    let root = crates_dir();
    let mut files = Vec::new();
    for krate in CRATES {
        rust_files(&root.join(krate).join("src"), &mut files);
    }
    rust_files(&root.join(CORE_CONSTRUCTORS), &mut files);
    let texts: Vec<(String, String)> = files
        .iter()
        .map(|p| {
            let rel = p
                .strip_prefix(&root)
                .expect("under crates")
                .to_string_lossy()
                .into_owned();
            (rel, code(&std::fs::read_to_string(p).expect("read")))
        })
        .collect();
    let mut bodies: BTreeSet<String> = ["BRep".to_string()].into();
    for (_, text) in &texts {
        bodies.extend(carriers(text));
    }
    // In core's constructors (`impl BRep`), `Self` is a body.
    let mut constructor_bodies = bodies.clone();
    constructor_bodies.insert("Self".to_string());
    let list_path = root.join("../tools/structural-tests/check_entry_points.txt");
    let list = listed(&std::fs::read_to_string(list_path).expect("list"));
    let mut problems = Vec::new();
    let mut seen = BTreeSet::new();
    for (path, text) in &texts {
        let kinds = if path.starts_with(CORE_CONSTRUCTORS) {
            &constructor_bodies
        } else {
            &bodies
        };
        for (name, holds_body, wrapped) in functions(text, kinds) {
            if !holds_body {
                continue;
            }
            let key = (path.clone(), name.clone());
            seen.insert(key.clone());
            if list.wrapped.contains(&key) {
                if !wrapped {
                    problems.push(format!("{path} {name}: listed, body is not kept_report!"));
                }
            } else if !list.excluded.contains(&key) {
                problems.push(format!("{path} {name}: returns a body, not listed"));
            }
        }
    }
    for key in list.wrapped.iter().chain(&list.excluded) {
        if !seen.contains(key) {
            problems.push(format!("{} {}: listed, not found", key.0, key.1));
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

#[test]
fn the_scanner_finds_a_planted_entry_point_and_its_wrapper() {
    let bodies: BTreeSet<String> = ["BRep".to_string(), "Out".to_string()].into();
    let text = "pub fn cut(a: BRep) -> Result<BRep, E> {\n    work(a)\n}\n\
                pub fn kept(a: BRep) -> Result<Out, E> {\n    popkern_core::kept_report!({ work(a) })\n}\n\
                pub fn count(a: &BRep) -> usize {\n    1\n}\n\
                impl X {\n    pub fn method(&self) -> Option<BRep> {\n        None\n    }\n}\n";
    let found = functions(text, &bodies);
    assert_eq!(
        found,
        vec![
            ("cut".to_string(), true, false),
            ("kept".to_string(), true, true),
            ("count".to_string(), false, false),
            ("method".to_string(), true, false),
        ]
    );
    assert_eq!(
        carriers("impl CarriesBodies for SweepResult {"),
        vec!["SweepResult"]
    );
    let rows = listed("# note\na.rs cut\nexcluded a.rs count a reason\n");
    assert!(rows.wrapped.contains(&("a.rs".into(), "cut".into())));
    assert!(rows.excluded.contains(&("a.rs".into(), "count".into())));
}
