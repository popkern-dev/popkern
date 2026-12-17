//! Structural rule: a `Part` is built in one place, `Part::from_validated`,
//! which checks its body with the serving profile (FD2 S4,
//! `docs/architecture/check-reports.md` §7.3). A `Part { .. }` literal
//! anywhere else would make a Part whose body nothing checked, read as
//! checked by callers.

use std::path::{Path, PathBuf};

fn part_src() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../crates/popkern-part/src")
        .canonicalize()
        .expect("popkern-part src")
}

/// The function holding each `Part {` struct literal in `text`: not the
/// type's own declaration, an `impl`, a return type, or another type
/// ending in `Part`.
fn literals(text: &str) -> Vec<String> {
    let code: String = text
        .lines()
        .map(|l| l.split("//").next().unwrap_or(""))
        .collect::<Vec<_>>()
        .join("\n");
    let mut out = Vec::new();
    for (i, _) in code.match_indices("Part {") {
        let before = &code[..i];
        let prev = before.chars().last();
        if prev.is_some_and(|c| c.is_alphanumeric() || c == '_') {
            continue; // `SplitPart {`, `ImprintedPart {`
        }
        let line = before.rsplit('\n').next().unwrap_or("");
        if line.contains("struct ")
            || line.contains("impl")
            || line.contains("for ")
            || line.trim_end().ends_with("->")
        {
            continue;
        }
        let fn_start = code[..i].rfind("fn ").map_or(0, |f| f + 3);
        out.push(
            code[fn_start..]
                .chars()
                .take_while(|c| c.is_alphanumeric() || *c == '_')
                .collect(),
        );
    }
    out
}

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).expect("dir").flatten() {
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

#[test]
fn a_part_is_built_only_by_from_validated() {
    let mut files = Vec::new();
    rust_files(&part_src(), &mut files);
    let mut found = Vec::new();
    for file in files {
        let text = std::fs::read_to_string(&file).expect("read");
        for name in literals(&text) {
            found.push((
                file.file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .into_owned(),
                name,
            ));
        }
    }
    assert_eq!(
        found,
        vec![("part.rs".to_string(), "from_validated".to_string())],
        "Part literals outside Part::from_validated"
    );
}

#[test]
fn the_scanner_finds_a_planted_literal() {
    let text = "pub struct Part {\n}\nimpl Part {\n}\nfn make() -> Part {\n    Part { brep }\n}\nfn other() { SplitPart { part } }\n";
    assert_eq!(literals(text), vec!["make".to_string()]);
}
