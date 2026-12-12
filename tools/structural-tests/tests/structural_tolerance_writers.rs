//! Structural test: vertex, edge and face tolerances are written only by
//! the tolerance policy (tolerant-modeling-foundations T1, T2; contract
//! items 5 and 6).
//!
//! A RATCHET over every non-test source file outside
//! `crates/popkern-core/src/topology/tolerance_policy*`: writes of an
//! entity's tolerance (`.tolerance = Some(..)`, `.tolerance = None`,
//! `set_entity_tolerance(`, `recover_entity_tolerance(`) are counted per
//! file against `tolerance_writers_baseline.txt`. The patterns are
//! textual: a body's `Tolerance` is not an `Option`, so `= Some(` and `=
//! None` only match entity data (and other types' optional tolerance
//! fields, which the baseline lists by file). Struct-literal copies in
//! Euler operators (an edge split copying its stamp to both halves) are
//! the contract, not writes, and are not matched. Code after a file's
//! first `#[cfg(test)]` line is a test module and is not counted. A file
//! fails when its count rises above its entry or it is absent and has
//! any; migrating a producer onto the policy lowers its entry (delete it
//! at zero). T2 exits with the baseline empty. Files whose matches are
//! other types' fields are listed with their reason (`NOT_ENTITY`).

use std::collections::BTreeMap;
use std::path::Path;

fn workspace_root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// The textual patterns of an entity tolerance write.
const PATTERNS: &[&str] = &[
    ".tolerance = Some(",
    ".tolerance = None",
    "set_entity_tolerance(",
    "recover_entity_tolerance(",
];

/// The policy's home: the only writer once T2 is done.
const POLICY: &[&str] = &["crates/popkern-core/src/topology/tolerance_policy"];

/// Files whose matches are not entity data, each with its reason.
const NOT_ENTITY: &[(&str, &str)] = &[
    (
        "crates/popkern-cli/src/args.rs",
        "a command-line argument's optional tolerance",
    ),
    (
        "crates/popkern-blend/src/apex_construction/exact_boundary_cap/multipatch_report_diagnostic.rs",
        "a diagnostic report's tolerance field",
    ),
    (
        "crates/popkern-core/src/healing/test_oracle.rs",
        "a test fixture planting an ordering defect",
    ),
];

/// Write occurrences in `text`'s production part (before its first
/// `#[cfg(test)]` line), function definitions excluded.
fn count(text: &str) -> usize {
    let production = text.split("\n#[cfg(test)]").next().unwrap_or_default();
    production
        .lines()
        .filter(|l| !l.trim_start().starts_with("//"))
        .map(|l| {
            PATTERNS
                .iter()
                .map(|p| {
                    l.match_indices(p)
                        .filter(|(i, _)| !l[..*i].ends_with("fn "))
                        .count()
                })
                .sum::<usize>()
        })
        .sum()
}

fn baseline() -> BTreeMap<String, usize> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tolerance_writers_baseline.txt");
    let text = std::fs::read_to_string(&path).unwrap_or_default();
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let (file, n) = l.rsplit_once(' ').expect("`path count`");
            (file.to_string(), n.parse().expect("count"))
        })
        .collect()
}

fn counts() -> BTreeMap<String, usize> {
    let root = workspace_root();
    let mut out = BTreeMap::new();
    for file in popkern_lints::find_rs_files(&root.join("crates")) {
        let rel = file
            .strip_prefix(&root)
            .expect("under root")
            .to_string_lossy()
            .replace('\\', "/");
        let test_file =
            rel.contains("/tests/") || rel.ends_with("_tests.rs") || rel.ends_with("/tests.rs");
        if test_file
            || POLICY.iter().any(|s| rel.starts_with(s))
            || NOT_ENTITY.iter().any(|(f, _)| rel == *f)
        {
            continue;
        }
        let n = count(&std::fs::read_to_string(&file).unwrap_or_default());
        if n > 0 {
            out.insert(rel, n);
        }
    }
    out
}

#[test]
fn entity_tolerances_are_written_only_by_the_policy() {
    let base = baseline();
    let now = counts();
    let mut problems = Vec::new();
    for (file, n) in &now {
        match base.get(file) {
            Some(b) if n <= b => {}
            Some(b) => problems.push(format!(
                "{file}: {n} tolerance writes, baseline {b}: report facts to the tolerance policy"
            )),
            None => problems.push(format!(
                "{file}: {n} tolerance writes, none allowed: report facts to the tolerance policy"
            )),
        }
    }
    for (file, b) in &base {
        let n = now.get(file).copied().unwrap_or(0);
        if n < *b {
            problems.push(format!(
                "{file}: down to {n} from {b}: lower its baseline entry (delete it at 0)"
            ));
        }
    }
    assert!(
        problems.is_empty(),
        "{} tolerance-writer ratchet problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

#[test]
fn the_ratchet_sees_a_write_and_skips_test_modules() {
    // Its own failing state: a write counts; a definition, a comment and
    // a test module do not.
    let text = "fn f(b: &mut BRep) {\n    b.edges[e].tolerance = Some(1e-6);\n    // v.tolerance = None\n}\npub fn set_entity_tolerance(x: u8) {}\n#[cfg(test)]\nmod tests {\n    fn g() { v.tolerance = None; }\n}\n";
    assert_eq!(count(text), 1);
}

/// Writes the current counts as the baseline:
/// `TOLERANCE_RATCHET_WRITE=1 cargo test -p popkern-structural-tests --test structural_tolerance_writers`.
#[test]
fn write_baseline_when_asked() {
    if std::env::var("TOLERANCE_RATCHET_WRITE").is_err() {
        return;
    }
    let mut text = String::from(
        "# Tolerance-writer RATCHET baseline (tolerant-modeling-foundations T1):\n\
         # per-file counts of entity tolerance writes outside the tolerance\n\
         # policy. Only ever lowered; T2 exits with this file empty.\n",
    );
    let total: usize = counts().values().sum();
    for (file, n) in counts() {
        text.push_str(&format!("{file} {n}\n"));
    }
    text.push_str(&format!("# total {total}\n"));
    std::fs::write(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tolerance_writers_baseline.txt"),
        text,
    )
    .expect("write");
}
