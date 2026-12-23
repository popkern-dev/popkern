//! Structural test: decisions are typed records with one writer
//! (`docs/architecture/decision-records.md` §7).
//!
//! - every decision catalogue (a library `impl DecisionDetail for`)
//!   names its sites as literals in its `fn site`, no two catalogues
//!   sharing one;
//! - the shadow file has one writer, `popkern-core/src/decision/`;
//! - no process-wide event list (a `static` `Mutex<Vec<..>>`) or
//!   `take_*_events` / `take_*_fallbacks` drain exists in library code:
//!   the seven deleted lists cannot come back;
//! - a scope is opened (`decision::record`, `Recording`) only by the
//!   crates that report to a user, and `decision::capture` only by the
//!   hand-offs `decision_handoffs.txt` lists as capturing: the kernel
//!   never reads its own records;
//! - every catalogue but core's is sourced by the replay report.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// Library sources under `crates/*/src` (relative path, text), test
/// files, in-file test modules and `//` comments removed.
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

/// The crate a `crates/<name>/src/..` path belongs to.
fn crate_of(file: &str) -> &str {
    file.split('/').nth(1).unwrap_or("")
}

/// Each catalogue's enum and the string literals of its `fn site`.
fn catalogues(sources: &[(String, String)]) -> BTreeMap<String, (String, BTreeSet<String>)> {
    let mut out = BTreeMap::new();
    for (file, text) in sources {
        let Some(i) = text.find("impl DecisionDetail for ") else {
            continue;
        };
        let rest = &text[i + "impl DecisionDetail for ".len()..];
        let name: String = rest
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        let sites = text[i..]
            .find("fn site(&self)")
            .map(|j| {
                let body = &text[i + j..];
                let end = body.find("\n    }\n").unwrap_or(body.len());
                body[..end]
                    .split('"')
                    .skip(1)
                    .step_by(2)
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
        out.insert(file.clone(), (name, sites));
    }
    out
}

/// Crates that open a decision scope: they report to a user.
const RECORDERS: [&str; 10] = [
    "popkern-history",
    "popkern-part",
    "popkern-script",
    "popkern-rhai",
    "popkern-assembly",
    "popkern-project",
    "popkern-live",
    "popkern-server",
    "popkern-cli",
    "popkern-examples",
];

/// Files `decision_handoffs.txt` marks `captures`.
fn capturing_files(root: &Path) -> BTreeSet<String> {
    std::fs::read_to_string(root.join("tools/structural-tests/decision_handoffs.txt"))
        .expect("decision_handoffs.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let mut words = l.split_whitespace();
            let file = words.next()?;
            let verdict = words.nth(1)?;
            (verdict == "captures").then(|| file.to_string())
        })
        .collect()
}

/// Whether a `use` line imports one of `words` from `decision`.
fn imports(text: &str, words: &[&str]) -> bool {
    text.lines().any(|line| {
        let line = line.trim_start();
        line.starts_with("use ")
            && line.contains("decision::")
            && line
                .split(|c: char| !(c.is_alphanumeric() || c == '_'))
                .any(|t| words.contains(&t))
    })
}

/// What is wrong with `sources` (library code) against the registers.
fn check(
    sources: &[(String, String)],
    capturing: &BTreeSet<String>,
    report_source: &str,
) -> Vec<String> {
    let mut problems = Vec::new();
    let catalogues = catalogues(sources);
    let mut seen: BTreeMap<String, String> = BTreeMap::new();
    for (file, (name, sites)) in &catalogues {
        if sites.is_empty() {
            problems.push(format!("{file}: catalogue {name} names no site"));
        }
        for site in sites {
            if let Some(other) = seen.insert(site.clone(), file.clone())
                && &other != file
            {
                problems.push(format!("site {site} is catalogued in {other} and {file}"));
            }
        }
        if name != "CoreDecision" && !report_source.contains(name.as_str()) {
            problems.push(format!(
                "catalogue {name} is not sourced by the replay report"
            ));
        }
    }
    for (file, text) in sources {
        let in_mechanism = file.starts_with("crates/popkern-core/src/decision/");
        if in_mechanism {
            continue;
        }
        if text.contains("shadow_line(") && file != "crates/popkern-core/src/trace.rs" {
            problems.push(format!("{file} writes the shadow file outside decision/"));
        }
        for line in text.lines() {
            let l = line.trim_start();
            if l.contains("static ") && l.contains("Mutex<Vec<") {
                problems.push(format!("{file}: a process-wide list `{}`", l.trim()));
            }
            if let Some(rest) = l.split("fn take_").nth(1) {
                let name: String = rest
                    .chars()
                    .take_while(|c| c.is_alphanumeric() || *c == '_')
                    .collect();
                if name.ends_with("events") || name.ends_with("fallbacks") {
                    problems.push(format!("{file}: a drain `take_{name}`"));
                }
            }
        }
        let records = text.contains("decision::record(")
            || text.contains("Recording::start(")
            || imports(text, &["record", "Recording"]);
        if records && !RECORDERS.contains(&crate_of(file)) {
            problems.push(format!("{file} records decisions in kernel code"));
        }
        let captures = text.contains("decision::capture(") || imports(text, &["capture"]);
        if captures && !capturing.contains(file) {
            problems.push(format!(
                "{file} captures but decision_handoffs.txt does not list it as capturing"
            ));
        }
    }
    problems.sort();
    problems.dedup();
    problems
}

fn report_source(root: &Path) -> String {
    std::fs::read_to_string(root.join("crates/popkern-history/src/replay_report_evidence.rs"))
        .expect("replay_report_evidence.rs")
}

#[test]
fn decisions_are_catalogued_with_one_writer() {
    let root = workspace_root();
    let sources = library_sources(&root);
    let catalogues = catalogues(&sources);
    let names: BTreeSet<&str> = catalogues.values().map(|(n, _)| n.as_str()).collect();
    for expected in ["CoreDecision", "BoolDecision", "FastenerDecision"] {
        assert!(names.contains(expected), "catalogue {expected} not found");
    }
    let problems = check(&sources, &capturing_files(&root), &report_source(&root));
    assert!(problems.is_empty(), "{problems:#?}");
}

/// The negative control: a planted list, drain, shadow writer, kernel
/// recorder, unlisted capture, duplicated site and unsourced catalogue
/// each fail.
#[test]
fn a_list_a_second_writer_or_a_kernel_recorder_fails() {
    let root = workspace_root();
    let mut sources = library_sources(&root);
    let planted = [
        (
            "crates/popkern-blend/src/planted_list.rs",
            "static EVENTS: Mutex<Vec<u32>> = Mutex::new(Vec::new());\n\
             pub fn take_planted_events() {}\n\
             fn f() { popkern_core::trace::shadow_line(\"x\"); }\n",
        ),
        (
            "crates/popkern-blend/src/planted_recorder.rs",
            "fn f() { let _ = popkern_core::decision::record(|| ()); }\n",
        ),
        (
            "crates/popkern-mesh/src/planted_capture.rs",
            "fn f() { let _ = popkern_core::decision::capture(|| ()); }\n",
        ),
        (
            "crates/popkern-draft/src/decision.rs",
            "impl DecisionDetail for DraftDecision {\n    fn site(&self) -> &'static str {\n        \"PrimaryFallback\"\n    }\n}\n",
        ),
    ];
    for (file, text) in planted {
        sources.push((file.to_string(), text.to_string()));
    }
    let problems = check(&sources, &capturing_files(&root), &report_source(&root));
    let expected = [
        "a process-wide list",
        "a drain `take_planted_events`",
        "writes the shadow file outside decision/",
        "planted_recorder.rs records decisions in kernel code",
        "planted_capture.rs captures but",
        "site PrimaryFallback is catalogued in",
        "catalogue DraftDecision is not sourced",
    ];
    for e in expected {
        assert!(
            problems.iter().any(|p| p.contains(e)),
            "expected a problem containing `{e}`: {problems:#?}"
        );
    }
}
