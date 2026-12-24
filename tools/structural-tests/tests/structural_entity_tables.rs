//! Structural test: a body's tables are written only through core.
//!
//! `EntityTable` lends out nothing for writing, so outside popkern-core a
//! direct write does not compile, except under the `negative-controls`
//! feature that lets tests damage a body. Three things could undo that
//! quietly, and are held here: the test-only impls losing their gate, a
//! crate turning the feature on for its library, and a table replaced
//! whole by an assignment, which the type cannot stop.

use std::path::{Path, PathBuf};

fn crates_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates")
}

const GATE: &str = "#[cfg(any(test, feature = \"negative-controls\"))]";

#[test]
fn direct_writes_are_for_tests() {
    let path = crates_dir().join("popkern-core/src/topology/entity_table.rs");
    let text = std::fs::read_to_string(path).expect("entity_table.rs");
    let lines: Vec<&str> = text.lines().collect();
    let mut gated = 0;
    for (i, line) in lines.iter().enumerate() {
        let lends = line.starts_with("impl")
            && (line.contains("DerefMut for") || line.contains("IntoIterator for &'a mut"));
        if lends {
            assert_eq!(lines[i - 1], GATE, "entity_table.rs:{}", i + 1);
            gated += 1;
        }
    }
    assert_eq!(
        gated, 2,
        "the test-only writes moved: point this test at them"
    );
}

#[test]
fn no_library_turns_direct_writes_on() {
    for entry in std::fs::read_dir(crates_dir()).expect("crates") {
        let manifest = entry.expect("entry").path().join("Cargo.toml");
        let Ok(text) = std::fs::read_to_string(&manifest) else {
            continue;
        };
        let mut section = "";
        for line in text.lines() {
            if line.starts_with('[') {
                section = line;
            } else if section == "[dependencies]" {
                assert!(
                    !line.contains("negative-controls"),
                    "{}: {line}",
                    manifest.display()
                );
            }
        }
    }
}

/// `body.faces = other.faces`, or the same by `mem::take` and its like.
fn replaces_a_table(line: &str) -> bool {
    const TABLES: [&str; 7] = [
        "vertices",
        "edges",
        "half_edges",
        "loops",
        "faces",
        "shells",
        "regions",
    ];
    let code = line.split("//").next().unwrap_or("").trim();
    TABLES.iter().any(|t| {
        let field = format!(".{t}");
        let assigned = code.split_once(" = ").is_some_and(|(to, from)| {
            let from = from.trim_end_matches(';').trim_end_matches(".clone()");
            to.ends_with(&field) && !to.contains("let ") && from.ends_with(&field)
        });
        let swapped = ["mem::swap(&mut ", "mem::replace(&mut "]
            .iter()
            .any(|m| code.contains(m) && code.contains(&format!("{field},")));
        assigned || swapped
    })
}

#[test]
fn no_table_is_replaced_whole_outside_core() {
    assert!(replaces_a_table("    out.faces = brep.faces.clone();"));
    assert!(replaces_a_table(
        "std::mem::swap(&mut a.edges, &mut b.edges);"
    ));
    assert!(!replaces_a_table("report.regions = merge_regions(hits);"));
    let mut found = Vec::new();
    for file in popkern_lints::find_rs_files(&crates_dir()) {
        let name = file.display().to_string();
        if name.contains("popkern-core") || name.contains("test") {
            continue;
        }
        let text = std::fs::read_to_string(&file).unwrap_or_default();
        for (i, line) in text.lines().enumerate() {
            if replaces_a_table(line) {
                found.push(format!("{name}:{}: {}", i + 1, line.trim()));
            }
        }
    }
    assert!(
        found.is_empty(),
        "tables replaced whole:\n{}",
        found.join("\n")
    );
}
