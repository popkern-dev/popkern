//! Structural test: every undecided outcome is registered and counted
//! (foundations plan W6.2, `undecided_register.txt`).
//!
//! Every enum variant named `Undecided` or `*Undecided` in library code
//! has a register entry naming it, every entry names a variant that
//! exists, and every name an entry is recorded as is a site of a
//! crate's decision catalogue, emitted through
//! `popkern_core::decision::emit` and rendered as a shadow line, so the
//! corpus counts it. An entry's `permitted` is `none`, `internal`, or the cells and
//! offsets where it is a pass.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// One register block's fields, continuation lines joined.
type Entry = BTreeMap<String, String>;

fn parse_register(text: &str) -> BTreeMap<String, Entry> {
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
                "register entry [{name}] appears twice"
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
                .unwrap_or_else(|| panic!("register line without a key: {line}"));
            entry.insert(key.trim().to_string(), value.trim().to_string());
            last_key = Some(key.trim().to_string());
        }
    }
    out
}

/// Library sources: every `crates/*/src` file but test modules.
fn library_sources(root: &Path) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let mut stack = vec![root.join("crates")];
    while let Some(dir) = stack.pop() {
        let Ok(read) = std::fs::read_dir(&dir) else {
            continue;
        };
        for e in read.flatten() {
            let p = e.path();
            if p.is_dir() {
                let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                if !matches!(name, "tests" | "benches" | "examples" | "target") {
                    stack.push(p);
                }
                continue;
            }
            let rel = p
                .strip_prefix(root)
                .expect("under root")
                .to_string_lossy()
                .replace('\\', "/");
            if !rel.ends_with(".rs")
                || !rel.contains("/src/")
                || rel.ends_with("_tests.rs")
                || rel.ends_with("/tests.rs")
            {
                continue;
            }
            if let Ok(text) = std::fs::read_to_string(&p) {
                out.push((rel, text));
            }
        }
    }
    out
}

/// `(file, Enum::Variant)` for every variant named `Undecided` or
/// `*Undecided`: a variant line inside an `enum` body.
fn undecided_variants(sources: &[(String, String)]) -> BTreeSet<(String, String)> {
    let mut out = BTreeSet::new();
    for (file, text) in sources {
        let mut enum_name: Option<String> = None;
        for line in text.lines() {
            let t = line.trim_start();
            if let Some(rest) = t
                .strip_prefix("pub enum ")
                .or_else(|| t.strip_prefix("pub(crate) enum "))
                .or_else(|| t.strip_prefix("pub(super) enum "))
                .or_else(|| t.strip_prefix("enum "))
            {
                enum_name = rest
                    .split(|c: char| !c.is_alphanumeric() && c != '_')
                    .next()
                    .map(str::to_string);
                continue;
            }
            if line.starts_with('}') {
                enum_name = None;
                continue;
            }
            let Some(name) = &enum_name else {
                continue;
            };
            let ident: String = t
                .chars()
                .take_while(|c| c.is_alphanumeric() || *c == '_')
                .collect();
            let after = t[ident.len()..].trim_start();
            let is_variant = line.starts_with("    ")
                && !line.starts_with("     ")
                && (after.is_empty()
                    || after.starts_with('{')
                    || after.starts_with('(')
                    || after.starts_with(','));
            if is_variant && ident.ends_with("Undecided") {
                out.insert((file.clone(), format!("{name}::{ident}")));
            }
        }
    }
    out
}

/// Whether `file` is part of a crate's decision catalogue (`src/decision.rs`
/// and its `decision_*.rs` parts, or a `src/decision/` module).
fn is_decision_catalogue(file: &str) -> bool {
    file.contains("/src/decision")
}

/// The site names of the decision catalogue: the string literals of
/// every `fn site` in a crate's decision module (`src/decision.rs` or
/// its parts), each an emitted record's site
/// (`docs/architecture/decision-records.md` §7).
fn recorded_names(sources: &[(String, String)]) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    for (file, text) in sources {
        if !is_decision_catalogue(file) {
            continue;
        }
        for (i, _) in text.match_indices("fn site(&self)") {
            let body = &text[i..];
            let end = body.find("\n    }").unwrap_or(body.len());
            let mut rest = &body[..end];
            while let Some(q) = rest.find('"') {
                let lit = &rest[q + 1..];
                let Some(close) = lit.find('"') else {
                    break;
                };
                out.insert(lit[..close].to_string());
                rest = &lit[close + 1..];
            }
        }
    }
    out
}

#[test]
fn every_undecided_outcome_is_registered_and_counted() {
    let root = workspace_root();
    let register = parse_register(
        &std::fs::read_to_string(root.join("tools/structural-tests/undecided_register.txt"))
            .expect("register"),
    );
    let sources = library_sources(&root);
    // The decision catalogues hold records of outcomes, not outcomes:
    // `DecisionKind::Undecided` labels a record, and a detail such as
    // `CoreDecision::ContactUndecided` records the registered outcome
    // whose register name is its site (checked below through
    // `recorded_as`).
    let variants: BTreeSet<_> = undecided_variants(&sources)
        .into_iter()
        .filter(|(file, _)| !is_decision_catalogue(file))
        .collect();
    let recorded = recorded_names(&sources);

    let keys = [
        "variant",
        "recorded_as",
        "outcome",
        "trigger",
        "permitted",
        "corpus_count",
        "mechanism",
        "task",
    ];
    let mut registered: BTreeSet<(String, String)> = BTreeSet::new();
    for (name, entry) in &register {
        for k in keys {
            assert!(
                entry.get(k).is_some_and(|v| !v.is_empty()),
                "register entry [{name}] lacks `{k}`"
            );
        }
        let mut variant = entry["variant"].split_whitespace();
        let (Some(file), Some(path)) = (variant.next(), variant.next()) else {
            panic!("[{name}] variant must be `<file> <Enum::Variant>`");
        };
        registered.insert((file.to_string(), path.to_string()));
        let permitted = entry["permitted"].as_str();
        assert!(
            permitted == "none"
                || permitted == "internal"
                || (permitted.starts_with("cells ") && permitted.contains(" offsets ")),
            "[{name}] permitted must be none, internal or `cells .. offsets ..`: {permitted}"
        );
        assert!(
            entry["task"].starts_with("PK-"),
            "[{name}] task must name a ledger task"
        );
        for r in entry["recorded_as"].split_whitespace() {
            assert!(
                recorded.contains(r),
                "[{name}] is recorded as `{r}`, which is no site of a decision catalogue \
                 (a crate's decision module, emitted through popkern_core::decision::emit)"
            );
        }
    }
    let unregistered: Vec<_> = variants.difference(&registered).collect();
    assert!(
        unregistered.is_empty(),
        "undecided variants with no register entry \
         (tools/structural-tests/undecided_register.txt): {unregistered:?}"
    );
    // Entries naming an `Undecided` variant must find it; the others name
    // undecided outcomes under other names (a decline's variant), which
    // must still exist in their file.
    for (file, path) in &registered {
        let variant = path.rsplit("::").next().unwrap_or(path);
        let text = sources
            .iter()
            .find(|(f, _)| f == file)
            .map(|(_, t)| t.as_str())
            .unwrap_or_else(|| panic!("register names {file}, which is not a library source"));
        assert!(
            text.contains(&format!("    {variant} {{"))
                || text.contains(&format!("    {variant}("))
                || text.contains(&format!("    {variant},")),
            "register names {path} in {file}, which does not define it"
        );
    }
}

/// The scanner finds a variant it must (a negative control on the scan:
/// a register with every entry gone would otherwise pass vacuously).
#[test]
fn the_variant_scan_sees_the_known_undecided_variants() {
    let sources = library_sources(&workspace_root());
    let variants = undecided_variants(&sources);
    for known in [
        "BoolError::RelationUndecided",
        "SurfaceContactKind::Undecided",
        "ValidationError::RingOrderUndecided",
        "BoundedRingCrossing::Undecided",
    ] {
        assert!(
            variants.iter().any(|(_, v)| v == known),
            "scan missed {known}: {variants:?}"
        );
    }
}
