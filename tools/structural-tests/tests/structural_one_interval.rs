//! Structural test: there is one interval type,
//! `popkern_math::interval::Interval`.
//!
//! The kernel once had two, and one of them did not round outward: its sum
//! of 0.1 and 0.2 left the true sum out. A struct with float ends `lo` and
//! `hi` that also does arithmetic is another one. A plain range may have
//! such ends; it may not add or multiply.

use std::path::{Path, PathBuf};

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

/// The structs of `text` with float ends that `text` also gives an
/// arithmetic operator.
fn interval_types(text: &str) -> Vec<String> {
    let mut found = Vec::new();
    for (at, _) in text.match_indices("struct ") {
        let rest = &text[at + "struct ".len()..];
        let Some((head, body)) = rest.split_once('{') else {
            continue;
        };
        let name = head.trim();
        let plain = !name.is_empty() && name.chars().all(|c| c.is_alphanumeric() || c == '_');
        let body = body.split('}').next().unwrap_or("");
        if !plain || !body.contains("lo: f64") || !body.contains("hi: f64") {
            continue;
        }
        let does = |op: &str| {
            text.lines().any(|line| {
                line.starts_with("impl")
                    && line.contains(op)
                    && line.trim_end().ends_with(&format!(" for {name} {{"))
            })
        };
        if ["Add", "Sub", "Mul", "Div"].into_iter().any(does) {
            found.push(name.to_string());
        }
    }
    found
}

#[test]
fn intervals_are_the_maths_crates() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    let mut files = Vec::new();
    rust_files(&crates, &mut files);
    let mut own = 0;
    let mut others = Vec::new();
    for file in files {
        let text = std::fs::read_to_string(&file).unwrap_or_default();
        let types = interval_types(&text);
        if file.ends_with("popkern-math/src/interval.rs") {
            own = types.len();
        } else {
            others.extend(types.iter().map(|t| format!("{}: {t}", file.display())));
        }
    }
    assert_eq!(own, 1, "the scan no longer sees the one interval type");
    assert!(
        others.is_empty(),
        "use popkern_math::interval::Interval: {others:#?}"
    );
}

#[test]
fn a_planted_type_is_found() {
    let planted = "struct Span {\n    lo: f64,\n    hi: f64,\n}\nimpl Add for Span {\n";
    assert_eq!(interval_types(planted), ["Span"]);
    let range = "struct Span {\n    lo: f64,\n    hi: f64,\n}\nimpl Clone for Span {\n";
    assert!(interval_types(range).is_empty());
}
