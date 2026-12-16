//! Structural test: one owning module per decision (foundations plan
//! §1.1 item 3, `decision_registry.txt`).
//!
//! Every entry's owners exist and hold their entry symbols, every
//! fallback rung and recorded decline it names is a site of a decision
//! catalogue, emitted as a typed record (an unrecorded fallback would be
//! a second authority; each catalogue's tests check the site's kind), and every
//! retired duplicate (a deleted file, a removed identifier) stays gone
//! from library code, comments aside.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// One registry block's fields, continuation lines joined.
type Entry = BTreeMap<String, String>;

fn parse_registry(text: &str) -> BTreeMap<String, Entry> {
    let mut out: BTreeMap<String, Entry> = BTreeMap::new();
    let mut current: Option<String> = None;
    let mut last_key: Option<String> = None;
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        if let Some(name) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            assert!(
                out.insert(name.to_string(), Entry::new()).is_none(),
                "registry entry [{name}] appears twice"
            );
            current = Some(name.to_string());
            last_key = None;
            continue;
        }
        let entry = out
            .get_mut(current.as_deref().expect("a field before any [entry]"))
            .expect("entry");
        if let Some(more) = line.strip_prefix("  ") {
            let key = last_key.as_ref().expect("a continuation before any key");
            let value = entry.get_mut(key).expect("key");
            value.push(' ');
            value.push_str(more.trim());
        } else {
            let (key, value) = line
                .split_once(':')
                .unwrap_or_else(|| panic!("registry line without a key: {line}"));
            entry.insert(key.trim().to_string(), value.trim().to_string());
            last_key = Some(key.trim().to_string());
        }
    }
    out
}

/// A `;`-separated list value, `none` empty.
fn list(entry: &Entry, key: &str) -> Vec<String> {
    let value = entry.get(key).map(String::as_str).unwrap_or("none");
    if value == "none" {
        return Vec::new();
    }
    value
        .split(';')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect()
}

/// Library sources (every `crates/*/src` file but test modules), with
/// comment lines removed.
fn library_code(root: &Path) -> Vec<(PathBuf, String)> {
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
        let Ok(rd) = std::fs::read_dir(dir) else {
            return;
        };
        for e in rd.flatten() {
            let p = e.path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().is_some_and(|x| x == "rs") {
                out.push(p);
            }
        }
    }
    let mut files = Vec::new();
    for c in std::fs::read_dir(root.join("crates"))
        .expect("crates")
        .flatten()
    {
        walk(&c.path().join("src"), &mut files);
    }
    files
        .into_iter()
        .filter(|p| {
            let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
            !(name.ends_with("_tests.rs") || name == "tests.rs")
        })
        .map(|p| {
            let text = std::fs::read_to_string(&p).unwrap_or_default();
            let code: Vec<&str> = text
                .lines()
                .filter(|l| !l.trim_start().starts_with("//"))
                .collect();
            (p, code.join("\n"))
        })
        .collect()
}

/// Whether `ident` occurs in `code` as a whole word.
fn has_word(code: &str, ident: &str) -> bool {
    let is_word = |c: char| c.is_alphanumeric() || c == '_';
    code.match_indices(ident).any(|(i, _)| {
        let before = code[..i].chars().next_back();
        let after = code[i + ident.len()..].chars().next();
        !before.is_some_and(is_word) && !after.is_some_and(is_word)
    })
}

/// The site names of every decision catalogue (a library
/// `impl DecisionDetail for`): the string literals of its `fn site`.
/// A catalogued site is emitted as a typed record and rendered to the
/// shadow file (`docs/architecture/decision-records.md` §7).
fn catalogued_sites(code: &[(PathBuf, String)]) -> std::collections::BTreeSet<String> {
    let mut out = std::collections::BTreeSet::new();
    for (_, text) in code {
        let Some(i) = text.find("impl DecisionDetail for ") else {
            continue;
        };
        let Some(j) = text[i..].find("fn site(&self)") else {
            continue;
        };
        let body = &text[i + j..];
        let end = body.find("\n    }\n").unwrap_or(body.len());
        out.extend(
            body[..end]
                .split('"')
                .skip(1)
                .step_by(2)
                .map(str::to_string),
        );
    }
    out
}

/// What is wrong with `registry` against the library `code` under `root`.
fn check(
    root: &Path,
    registry: &BTreeMap<String, Entry>,
    code: &[(PathBuf, String)],
) -> Vec<String> {
    let mut problems = Vec::new();
    for (name, entry) in registry {
        let owners = list(entry, "owner");
        if owners.is_empty() {
            problems.push(format!("[{name}] names no owner"));
        }
        for owner in owners {
            if !root.join(&owner).is_file() {
                problems.push(format!("[{name}] owner {owner} is missing"));
            }
        }
        for item in list(entry, "entry") {
            let (file, symbol) = item
                .split_once(' ')
                .unwrap_or_else(|| panic!("[{name}] entry without a symbol: {item}"));
            let held =
                std::fs::read_to_string(root.join(file)).is_ok_and(|t| t.contains(symbol.trim()));
            if !held {
                problems.push(format!("[{name}] {file} does not hold `{}`", symbol.trim()));
            }
        }
        let sites = catalogued_sites(code);
        for rung in list(entry, "rungs")
            .into_iter()
            .chain(list(entry, "declines"))
        {
            if !sites.contains(&rung) {
                problems.push(format!(
                    "[{name}] rung {rung} is no catalogued decision site"
                ));
            }
        }
        for retired in list(entry, "retired") {
            if retired.contains('/') {
                if root.join(&retired).exists() {
                    problems.push(format!("[{name}] retired path {retired} is back"));
                }
            } else if let Some((p, _)) = code.iter().find(|(_, c)| has_word(c, &retired)) {
                problems.push(format!(
                    "[{name}] retired `{retired}` is back in {}",
                    p.display()
                ));
            }
        }
    }
    problems
}

#[test]
fn every_decision_has_one_recorded_authority() {
    let root = workspace_root();
    let text = std::fs::read_to_string(root.join("tools/structural-tests/decision_registry.txt"))
        .expect("decision_registry.txt");
    let registry = parse_registry(&text);
    assert!(
        registry.len() >= 5,
        "the closure contract names five decisions"
    );
    let problems = check(&root, &registry, &library_code(&root));
    assert!(problems.is_empty(), "{problems:#?}");
}

/// The negative control: a registry naming a missing owner, an absent
/// symbol, an unrecorded rung and a retired identifier still in use
/// fails on each.
#[test]
fn a_returned_duplicate_or_an_unrecorded_rung_fails() {
    let root = workspace_root();
    let planted = parse_registry(
        "[planted]\n\
         owner: crates/popkern-bool/src/no_such_authority.rs\n\
         entry: crates/popkern-core/src/topology/neighbourhood.rs fn no_such_symbol\n\
         rungs: NoSuchFallbackLine\n\
         retired: zero_thickness_findings\n",
    );
    let problems = check(&root, &planted, &library_code(&root));
    assert_eq!(problems.len(), 4, "{problems:#?}");
}
