//! Structural test: which pieces of a boolean's cut are one is found once.
//!
//! The search for "this edge is that edge" ran four times over one cut, in
//! the complex, the hole repair, the assembler and the history, and one of
//! the four left out the removed duplicates. Each search listed in
//! `partner_searches.txt` is called from the files listed there and from
//! nowhere else; whoever needs the answer reads `complex/links.rs`.

use std::collections::BTreeSet;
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

/// Whether `text` calls `name` outside its own definition and comments.
fn calls(text: &str, name: &str) -> bool {
    let call = format!("{name}(");
    text.split("#[cfg(test)]\nmod tests {")
        .next()
        .unwrap_or("")
        .lines()
        .filter(|l| !l.trim_start().starts_with("//"))
        .any(|l| l.contains(&call) && !l.contains(&format!("fn {call}")))
}

#[test]
fn a_partner_is_looked_for_in_one_place() {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    let src = here.join("../../crates/popkern-bool/src");
    let src = src.canonicalize().expect("popkern-bool");
    let mut files = Vec::new();
    rust_files(&src, &mut files);
    let listed: BTreeSet<(String, String)> =
        std::fs::read_to_string(here.join("partner_searches.txt"))
            .expect("partner_searches.txt")
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|l| {
                let mut words = l.splitn(3, ' ');
                let mut word = || words.next().unwrap_or("").to_string();
                let row = (word(), word());
                assert!(!word().trim().is_empty(), "a row without a reason: {l}");
                row
            })
            .collect();
    let names: BTreeSet<&String> = listed.iter().map(|(n, _)| n).collect();
    let mut found = BTreeSet::new();
    for file in files {
        if file.to_string_lossy().contains("tests") {
            continue;
        }
        let text = std::fs::read_to_string(&file).expect("source");
        let at = file.strip_prefix(&src).expect("inside").display();
        for name in &names {
            if calls(&text, name) {
                found.insert(((*name).clone(), at.to_string()));
            }
        }
    }
    assert_eq!(
        found, listed,
        "partner searches: found (left), listed (right)"
    );
}

#[test]
fn a_call_is_told_from_a_definition() {
    assert!(calls("    let e = unify_spans(a, b);\n", "unify_spans"));
    assert!(!calls("pub(crate) fn unify_spans(\n", "unify_spans"));
    assert!(!calls("// unify_spans(a)\n", "unify_spans"));
}
