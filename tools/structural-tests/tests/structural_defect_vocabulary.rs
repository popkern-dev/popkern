//! Structural rule: the defect vocabulary carries evidence, never text
//! (`docs/architecture/check-reports.md` §6, FD2 S2).
//!
//! `Defect`, `QualityDefect`, `DefectRecord` and `Remediation` are what
//! validation and healing say is wrong with a body and what to do about
//! it. A finding there is typed (handles, measurements, kinds); its
//! description is rendered from it. This holds them at no `String`
//! field, a ratchet at zero.

use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// The item `kind name` in `text` (an enum or struct), from its keyword
/// to its closing brace, comments dropped.
fn item<'a>(text: &'a str, kind: &str, name: &str) -> Option<&'a str> {
    let start = text.find(&format!("pub {kind} {name} "))?;
    let open = start + text[start..].find('{')?;
    let mut depth = 0usize;
    for (i, c) in text[open..].char_indices() {
        match c {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(&text[start..=open + i]);
                }
            }
            _ => {}
        }
    }
    None
}

/// Lines of `item` naming `String` outside comments.
fn string_fields(item: &str) -> Vec<String> {
    item.lines()
        .map(|l| l.split("//").next().unwrap_or(""))
        .filter(|l| l.contains("String"))
        .map(|l| l.trim().to_string())
        .collect()
}

const ITEMS: [(&str, &str, &str); 4] = [
    (
        "crates/popkern-core/src/validation/report/defect.rs",
        "enum",
        "Defect",
    ),
    (
        "crates/popkern-core/src/validation/report/quality.rs",
        "enum",
        "QualityDefect",
    ),
    (
        "crates/popkern-core/src/healing/diagnostics.rs",
        "struct",
        "DefectRecord",
    ),
    (
        "crates/popkern-core/src/healing/diagnostics.rs",
        "struct",
        "Remediation",
    ),
];

#[test]
fn the_defect_vocabulary_holds_no_strings() {
    let root = workspace_root();
    let mut found = Vec::new();
    for (file, kind, name) in ITEMS {
        let text = std::fs::read_to_string(root.join(file)).expect(file);
        let body = item(&text, kind, name).unwrap_or_else(|| panic!("{kind} {name} not in {file}"));
        for line in string_fields(body) {
            found.push(format!("{name}: {line}"));
        }
    }
    assert!(
        found.is_empty(),
        "type the evidence, render the text:\n{}",
        found.join("\n")
    );
}

#[test]
fn a_planted_string_field_is_found() {
    let planted =
        "pub enum QualityDefect {\n    Odd {\n        why: String, // a note\n    },\n}\n";
    let body = item(planted, "enum", "QualityDefect").expect("item");
    assert_eq!(string_fields(body), vec!["why: String,".to_string()]);
    let clean = "pub struct Remediation {\n    // A String in a comment is no field.\n    pub action: A,\n}\n";
    assert!(string_fields(item(clean, "struct", "Remediation").expect("item")).is_empty());
}
