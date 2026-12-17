//! Structural test: the kernel has one resolution (FD3,
//! docs/architecture/fixed-resolution.md).
//!
//! `Tolerance::default()` is the resolution (`popkern_core::resolution`).
//! Library code builds a `Tolerance` with another value only as a named
//! local band: a stage working at a quarter of the resolution, a screen
//! at twice it, a solver handed a reach, the STEP reader working in the
//! file's units. Each file that does is listed in `resolution_bands.txt`
//! with its count and its reason; a new site, or a listed file building
//! more, fails until it is listed with its reason, and a file building
//! fewer must lower its entry (delete it at zero). Code after a file's
//! first `#[cfg(test)]` line, test files and core's `tolerance.rs` (the
//! builders' definitions) are not counted. The two documents' choices
//! that remain until the flip (PK-462's unit scaling, `Model::with_tolerance`)
//! are listed as the transitional rule, removal dated to stage S3.

use std::collections::BTreeMap;
use std::path::Path;

fn workspace_root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// The textual patterns of a tolerance built with another value.
const PATTERNS: &[&str] = &[
    ".with_linear(",
    ".with_angular(",
    ".with_parametric(",
    ".with_solver(",
    ".with_numerical_floor(",
    ".with_approximation(",
    "Model::with_tolerance(",
    "set_build_tolerance(",
    "tolerance.scale(",
];

/// The builders' own home.
const DEFINITIONS: &[&str] = &["crates/popkern-core/src/tolerance.rs"];

fn count(text: &str) -> usize {
    let production = popkern_lints::production_text(text);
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

/// `path count reason` per line.
fn listed() -> BTreeMap<String, (usize, String)> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("resolution_bands.txt");
    let text = std::fs::read_to_string(&path).unwrap_or_default();
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut parts = l.splitn(3, ' ');
            let file = parts.next().expect("path").to_string();
            let n = parts.next().expect("count").parse().expect("count");
            let reason = parts.next().unwrap_or("").trim().to_string();
            (file, (n, reason))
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
        let name = rel.rsplit('/').next().unwrap_or("");
        let test_file = rel.contains("/tests/")
            || rel.contains("/integration_tests")
            || name.contains("_tests")
            || name.contains("test_helpers")
            || name == "tests.rs"
            || rel.contains("/examples/");
        if test_file || DEFINITIONS.contains(&rel.as_str()) {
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
fn only_named_bands_build_another_tolerance() {
    let list = listed();
    let now = counts();
    let mut problems = Vec::new();
    for (file, n) in &now {
        match list.get(file) {
            Some((b, reason)) if n == b && !reason.is_empty() => {}
            Some((_, reason)) if reason.is_empty() => {
                problems.push(format!("{file}: listed without a reason"))
            }
            Some((b, _)) => problems.push(format!(
                "{file}: {n} tolerances built, listed {b}: list each band with its reason"
            )),
            None => problems.push(format!(
                "{file}: {n} tolerances built with another value: the kernel has one \
                 resolution; read it, or list a named band in resolution_bands.txt"
            )),
        }
    }
    for file in list.keys() {
        if !now.contains_key(file) {
            problems.push(format!("{file}: listed but builds none: delete its entry"));
        }
    }
    assert!(
        problems.is_empty(),
        "{} resolution-authority problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

#[test]
fn the_authority_sees_a_band_and_skips_tests_and_definitions() {
    // Its own failing state: a build counts; a definition, a comment and
    // a test module do not.
    let text = "fn f(t: Tolerance) {\n    let b = t.with_linear(1e-3);\n    // t.with_linear(2.0)\n}\npub fn with_linear(x: u8) {}\n#[cfg(test)]\nmod tests {\n    fn g() { t.with_linear(1.0); }\n}\n";
    assert_eq!(count(text), 1);
}

/// Prints the current counts for listing: `RESOLUTION_LIST=1 cargo test
/// -p popkern-structural-tests --test structural_resolution_authority -- --nocapture`.
#[test]
fn print_counts_when_asked() {
    if std::env::var("RESOLUTION_LIST").is_err() {
        return;
    }
    for (file, n) in counts() {
        println!("{file} {n}");
    }
}
