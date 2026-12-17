//! Structural test: bare numeric thresholds in decision code are a
//! ratchet that only falls (FD3, docs/architecture/fixed-resolution.md
//! S2; foundations-first plan §3.3).
//!
//! A decision that compares a length, an angle, a parameter or a
//! residual reads the `Tolerance` method for its kind of quantity, not a
//! bare number. This test counts, per crate, the library places that
//! compare against or floor at a small float literal: a comparison
//! operator followed by one (`< 1e-9`, `<= 0.001`), or `.max(` / `.min(`
//! of one. Not every match is a length (a parameter fraction, a residual
//! ratio, a count's share can be dimensionless); the count is the
//! work-list each area of the plan brings down as its groundwork, and
//! the scale-covariance probe (`popkern_core::resolution::with_scale`)
//! finds the length constants among them that a scene reaches. Code
//! after a file's first `#[cfg(test)]` line and test files are not
//! counted. A crate's count may only fall: lower its baseline entry when
//! it does.

use std::collections::BTreeMap;
use std::path::Path;

fn workspace_root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// Whether `s` (text after an operator or an opening parenthesis) starts
/// with a small float literal: an optional minus, digits, a decimal
/// point or an exponent, and a value under one.
fn small_literal(s: &str) -> bool {
    let s = s.trim_start();
    let s = s.strip_prefix('-').unwrap_or(s);
    let end = s
        .char_indices()
        .find(|&(i, c)| {
            !(c.is_ascii_digit()
                || c == '.'
                || c == '_'
                || c == 'e'
                || c == 'E'
                || ((c == '-' || c == '+') && i > 0 && matches!(&s[i - 1..i], "e" | "E")))
        })
        .map_or(s.len(), |(i, _)| i);
    let lit = s[..end].trim_end_matches("_f64").replace('_', "");
    if !(lit.contains('.') || lit.contains('e') || lit.contains('E')) {
        return false;
    }
    lit.parse::<f64>().is_ok_and(|v| v > 0.0 && v < 1.0)
}

/// Threshold occurrences in one line.
fn count_line(l: &str) -> usize {
    let mut n = 0;
    for op in ["<=", ">=", "<", ">"] {
        for (i, _) in l.match_indices(op) {
            // `<=` is also matched by `<`; skip the shorter overlap, and
            // generics, arrows and shifts.
            let rest = &l[i + op.len()..];
            if (op.len() == 1 && rest.starts_with('='))
                || (op == ">" && l[..i].ends_with('-'))
                || (op == "<" && l[..i].ends_with('<'))
                || (op == ">" && l[..i].ends_with('>'))
            {
                continue;
            }
            if small_literal(rest) {
                n += 1;
            }
        }
    }
    for call in [".max(", ".min("] {
        for (i, _) in l.match_indices(call) {
            if small_literal(&l[i + call.len()..]) {
                n += 1;
            }
        }
    }
    n
}

fn count(text: &str) -> usize {
    popkern_lints::production_text(text)
        .lines()
        .filter(|l| !l.trim_start().starts_with("//"))
        .map(count_line)
        .sum()
}

fn counts() -> BTreeMap<String, usize> {
    let root = workspace_root();
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    for file in popkern_lints::find_rs_files(&root.join("crates")) {
        let rel = file
            .strip_prefix(&root)
            .expect("under root")
            .to_string_lossy()
            .replace('\\', "/");
        let name = rel.rsplit('/').next().unwrap_or("");
        let test_file = rel.contains("/tests/")
            || rel.contains("/integration_tests")
            || rel.contains("/examples/")
            || rel.contains("/benches/")
            || name.contains("_tests")
            || name.contains("test_helpers")
            || name == "tests.rs";
        if test_file {
            continue;
        }
        let krate = rel.split('/').nth(1).unwrap_or("").to_string();
        let n = count(&std::fs::read_to_string(&file).unwrap_or_default());
        if n > 0 {
            *out.entry(krate).or_default() += n;
        }
    }
    out
}

fn baseline() -> BTreeMap<String, usize> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("bare_thresholds_baseline.txt");
    std::fs::read_to_string(&path)
        .unwrap_or_default()
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let (k, n) = l.rsplit_once(' ').expect("`crate count`");
            (k.to_string(), n.parse().expect("count"))
        })
        .collect()
}

#[test]
fn bare_thresholds_only_fall() {
    let base = baseline();
    let now = counts();
    let mut problems = Vec::new();
    for (krate, n) in &now {
        let b = base.get(krate).copied().unwrap_or(0);
        if *n > b {
            problems.push(format!(
                "{krate}: {n} bare thresholds, baseline {b}: read the Tolerance method for the \
                 quantity (length, angle, parameter, residual), not a literal"
            ));
        }
    }
    for (krate, b) in &base {
        let n = now.get(krate).copied().unwrap_or(0);
        if n < *b {
            problems.push(format!(
                "{krate}: down to {n} from {b}: lower its baseline entry"
            ));
        }
    }
    assert!(
        problems.is_empty(),
        "{} bare-threshold ratchet problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

#[test]
fn the_ratchet_sees_thresholds_and_skips_the_rest() {
    // Its own failing state: comparisons and floors at small literals
    // count; generics, arrows, integers, large values, comments and test
    // modules do not.
    let text = "fn f(d: f64) -> bool {\n    let a = d < 1e-9;\n    let b = d <= 0.001 && d.max(1.0e-12) > 2.0;\n    let v: Vec<u8> = Vec::new();\n    let c = d < 3;\n    // d < 1e-6\n    a\n}\nfn g() -> Option<f64> { None }\n#[cfg(test)]\nmod tests {\n    fn h(d: f64) -> bool { d < 1e-3 }\n}\n";
    assert_eq!(count(text), 3);
}

/// Writes the current counts as the baseline:
/// `BARE_THRESHOLDS_WRITE=1 cargo test -p popkern-structural-tests --test structural_bare_thresholds`.
#[test]
fn write_baseline_when_asked() {
    if std::env::var("BARE_THRESHOLDS_WRITE").is_err() {
        return;
    }
    let now = counts();
    let total: usize = now.values().sum();
    let mut text = String::from(
        "# Bare-threshold RATCHET baseline (FD3 S2): per crate, library places\n\
         # comparing against or flooring at a small float literal. Only ever\n\
         # lowered; each area of the foundations plan works its crates down.\n",
    );
    for (k, n) in &now {
        text.push_str(&format!("{k} {n}\n"));
    }
    text.push_str(&format!("# total {total}\n"));
    std::fs::write(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("bare_thresholds_baseline.txt"),
        text,
    )
    .expect("write");
}
