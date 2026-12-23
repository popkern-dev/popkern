//! Structural test: every fallback is a rung of a listed ladder
//! (docs/architecture/fallback-ladders.md §7, `ladder_register.txt`).
//!
//! - every `popkern_core::ladder!` enum in library code has a block with
//!   the same rungs in the same order, and every declared block an enum;
//! - every decision of kind `FellBack` is written by a climb
//!   (`Climb::fell_back`), or its site is named by a pending block;
//! - a pending ladder names a file that exists and the task that
//!   declares it, and their number only falls.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Ladders still written as control flow. Lower it when one is declared;
/// it never rises: a new fallback is declared from the start.
const PENDING: usize = 8;

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

type Entry = BTreeMap<String, String>;

fn parse_register(text: &str) -> BTreeMap<String, Entry> {
    let mut out: BTreeMap<String, Entry> = BTreeMap::new();
    let mut current = String::new();
    let mut last_key = String::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        if let Some(name) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            assert!(
                out.insert(name.to_string(), Entry::new()).is_none(),
                "[{name}] appears twice"
            );
            current = name.to_string();
            continue;
        }
        let entry = out.get_mut(&current).expect("a field before any [ladder]");
        if let Some(more) = line.strip_prefix("  ") {
            let value = entry
                .get_mut(&last_key)
                .expect("a continuation before any key");
            value.push(' ');
            value.push_str(more.trim());
        } else {
            let (key, value) = line.split_once(':').expect("`key: value`");
            entry.insert(key.trim().to_string(), value.trim().to_string());
            last_key = key.trim().to_string();
        }
    }
    out
}

fn list(entry: &Entry, key: &str) -> Vec<String> {
    entry
        .get(key)
        .map(|v| v.split(';').map(|s| s.trim().to_string()).collect())
        .unwrap_or_default()
}

/// Library sources (relative path, text without comments or test items).
fn library_sources(root: &Path) -> Vec<(String, String)> {
    popkern_lints::find_rs_files(&root.join("crates"))
        .into_iter()
        .filter_map(|p| {
            let rel = p
                .strip_prefix(root)
                .ok()?
                .to_string_lossy()
                .replace('\\', "/");
            let name = rel.rsplit('/').next().unwrap_or("").to_string();
            let library = rel.contains("/src/")
                && !rel.contains("/tests/")
                && !name.ends_with("_tests.rs")
                && name != "tests.rs";
            library.then(|| {
                let text = std::fs::read_to_string(&p).unwrap_or_default();
                let code: Vec<String> = popkern_lints::production_text(&text)
                    .lines()
                    .map(|l| match l.trim_start().starts_with("//") {
                        true => String::new(),
                        false => l.to_string(),
                    })
                    .collect();
                (rel, code.join("\n"))
            })
        })
        .collect()
}

/// A declared ladder: its enum, file, question and rung names.
struct Ladder {
    name: String,
    file: String,
    question: String,
    names: Vec<String>,
}

/// Every `ladder!` invocation of library code.
fn declared(sources: &[(String, String)]) -> Vec<Ladder> {
    let mut out = Vec::new();
    for (file, text) in sources {
        for (i, call) in text.match_indices("ladder! {") {
            let body = &text[i + call.len()..];
            let Some(at) = body.find("enum ") else {
                continue;
            };
            let end = body.find("\n    }\n").unwrap_or(body.len());
            let head = &body[at + 5..end];
            let name: String = head.chars().take_while(|c| c.is_alphanumeric()).collect();
            // The question, then one label a rung.
            let mut literals = head.split('"').skip(1).step_by(2).map(str::to_string);
            let question = literals.next().unwrap_or_default();
            out.push(Ladder {
                name,
                file: file.clone(),
                question,
                names: literals.collect(),
            });
        }
    }
    out
}

/// The variants of each decision catalogue whose kind is `FellBack`.
fn fallback_variants(sources: &[(String, String)]) -> Vec<String> {
    let mut out = Vec::new();
    for (_, text) in sources {
        let Some(i) = text.find("impl DecisionDetail for ") else {
            continue;
        };
        let Some(j) = text[i..].find("fn kind(&self)") else {
            continue;
        };
        let body = &text[i + j..];
        let body = &body[..body.find("\n    }\n").unwrap_or(body.len())];
        for (k, _) in body.match_indices("FellBack {") {
            // The arm's pattern stands before the last `=>`.
            let before = &body[..k];
            let Some(arrow) = before.rfind("=>") else {
                continue;
            };
            if let Some(v) = before[..arrow].rfind("Self::") {
                out.push(
                    before[v + 6..]
                        .chars()
                        .take_while(|c| c.is_alphanumeric())
                        .collect(),
                );
            }
        }
    }
    out
}

fn check(
    root: &Path,
    register: &BTreeMap<String, Entry>,
    sources: &[(String, String)],
) -> Vec<String> {
    let mut problems = Vec::new();
    let ladders = declared(sources);
    for l in &ladders {
        match register.get(&l.question) {
            None => problems.push(format!("{} ({}) is not listed", l.question, l.file)),
            Some(entry) => {
                if list(entry, "names") != l.names {
                    problems.push(format!(
                        "[{}] rungs differ: the code has {:?}",
                        l.question, l.names
                    ));
                }
                let tests: String = list(entry, "tests")
                    .iter()
                    .filter_map(|f| std::fs::read_to_string(root.join(f)).ok())
                    .collect();
                for name in l.names.iter().chain([&l.question]) {
                    // Named whole, or in a climb's rendered line.
                    let named = [format!("\"{name}\""), format!("{name} served")];
                    if !named.iter().any(|n| tests.contains(n)) {
                        problems.push(format!("[{}] no test reaches `{name}`", l.question));
                    }
                }
                if entry.get("rungs") != Some(&format!("{} {}", l.name, l.file)) {
                    problems.push(format!("[{}] is {} {}", l.question, l.name, l.file));
                }
            }
        }
    }
    let mut pending_sites = Vec::new();
    let mut pending = 0;
    for (question, entry) in register {
        if let Some(file) = entry.get("pending") {
            pending += 1;
            pending_sites.extend(list(entry, "sites"));
            if !root.join(file).is_file() {
                problems.push(format!("[{question}] {file} does not exist"));
            }
            if !entry.get("task").is_some_and(|t| t.starts_with("PK-")) {
                problems.push(format!("[{question}] names no task"));
            }
        } else if !ladders.iter().any(|l| &l.question == question) {
            problems.push(format!("[{question}] is declared nowhere"));
        }
    }
    if pending != PENDING {
        problems.push(format!("{pending} pending ladders, {PENDING} expected"));
    }
    for variant in fallback_variants(sources) {
        for (file, text) in sources {
            if text.contains("impl DecisionDetail for ") {
                continue;
            }
            for (i, _) in text.match_indices(&format!("Decision::{variant}")) {
                let next = text[i + "Decision::".len() + variant.len()..]
                    .chars()
                    .next();
                if next.is_some_and(|c| c.is_alphanumeric()) {
                    continue;
                }
                let before = &text[i.saturating_sub(160)..i];
                let written = before.rfind("emit(").map(|e| e as isize).unwrap_or(-1)
                    > before.rfind("fell_back(").map(|e| e as isize).unwrap_or(-1);
                if written && !pending_sites.contains(&variant) {
                    problems.push(format!("{file} writes {variant} outside a climb"));
                }
            }
        }
    }
    problems
}

fn register(root: &Path) -> BTreeMap<String, Entry> {
    parse_register(
        &std::fs::read_to_string(root.join("tools/structural-tests/ladder_register.txt"))
            .expect("ladder_register.txt"),
    )
}

#[test]
fn every_fallback_is_a_rung_of_a_listed_ladder() {
    let root = workspace_root();
    let sources = library_sources(&root);
    assert!(fallback_variants(&sources).len() > 5, "the catalogues");
    let problems = check(&root, &register(&root), &sources);
    assert!(problems.is_empty(), "{problems:#?}");
}

/// The negative control: an unlisted ladder, a rung added to a listed
/// one, a rung no test names, a listed ladder nobody declares and a
/// fallback line written outside a climb each fail.
#[test]
fn an_unlisted_rung_or_a_line_outside_a_climb_fails() {
    let root = workspace_root();
    let mut register = register(&root);
    register.insert("nobody's".into(), Entry::new());
    register
        .get_mut("imprint")
        .expect("listed")
        .insert("names".into(), "partition imprint".into());
    register
        .get_mut("perturbation")
        .expect("listed")
        .insert("tests".into(), "AGENTS.md".into());
    let mut sources = library_sources(&root);
    sources.push((
        "crates/popkern-blend/src/planted.rs".into(),
        "popkern_core::ladder! {\n    enum Planted: \"planted\" {\n        A => \"a\",\n    }\n}\n\
         fn f() { emit(FastenerDecision::TapToolFallback(x)); }\n"
            .into(),
    ));
    let problems = check(&root, &register, &sources);
    for expected in [
        "planted (crates/popkern-blend/src/planted.rs) is not listed",
        "[imprint] rungs differ",
        "[perturbation] no test reaches `perturbed retry`",
        "[nobody's] is declared nowhere",
        "writes TapToolFallback outside a climb",
    ] {
        assert!(
            problems.iter().any(|p| p.contains(expected)),
            "expected `{expected}`: {problems:#?}"
        );
    }
}
