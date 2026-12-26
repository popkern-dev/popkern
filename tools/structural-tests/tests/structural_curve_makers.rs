//! Structural test: every function that makes a `CurveOnSurface` is listed
//! in `curve_makers.txt` with how it accounts for the curve.
//!
//! The account (`popkern_core::geometry::curve_account`) has no default, so
//! the compiler holds a maker to giving one. It cannot tell an honest one
//! from "the caller gave me this": the list can.

use std::collections::BTreeMap;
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

/// How the text of a curve's literal accounts for it.
fn account_of(literal: &str) -> &'static str {
    let Some((_, given)) = literal.split_once("account") else {
        // `..curve.clone()`: every other field is the curve's.
        return if literal.contains("..") {
            "kept"
        } else {
            "none"
        };
    };
    let ways = [
        ("CurveAccount::exact(", "exact"),
        ("CurveAccount::fitted(", "fitted"),
        ("CurveAccount::marched(", "marched"),
        ("CurveAccount::shared(", "shared"),
        ("CurveAccount::given(", "given"),
        ("account_between(", "piece"),
        (".piece(", "piece"),
    ];
    let named = ways.into_iter().find(|(text, _)| given.contains(text));
    named.map_or("kept", |(_, way)| way)
}

/// The literals of `text`, a file's library code: the function each stands
/// in and how it accounts for its curve.
fn makers(text: &str) -> Vec<(String, &'static str)> {
    const LITERAL: &str = "CurveOnSurface {";
    let library = text.split("#[cfg(test)]\nmod ").next().unwrap_or(text);
    let mut found = Vec::new();
    for (at, _) in library.match_indices(LITERAL) {
        let line = library[..at].rsplit('\n').next().unwrap_or("");
        let before = line.trim_end_matches("popkern_core::geometry::curve_on_surface::");
        let declares = ["struct ", "impl ", "for ", "-> "];
        if declares.iter().any(|d| before.ends_with(d)) || before.contains("//") {
            continue;
        }
        let mut depth = 0;
        let body = &library[at + LITERAL.len() - 1..];
        let end = body.char_indices().find(|(_, c)| {
            depth += i32::from(*c == '{') - i32::from(*c == '}');
            depth == 0
        });
        let literal = &body[..end.map_or(body.len(), |(i, _)| i)];
        let function = library[..at].rmatch_indices("fn ").find_map(|(i, _)| {
            let name: String = library[i + 3..]
                .chars()
                .take_while(|c| c.is_alphanumeric() || *c == '_')
                .collect();
            (!name.is_empty()).then_some(name)
        });
        found.push((function.unwrap_or_default(), account_of(literal)));
    }
    found
}

type Rows = BTreeMap<String, usize>;

fn listed() -> Rows {
    include_str!("../curve_makers.txt")
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let words: Vec<&str> = l.split_whitespace().collect();
            let reason = words.len() > 4;
            assert!(words.len() >= 4, "file function account count: {l}");
            assert!(
                words[2] != "given" || reason,
                "a curve no intersection made says why: {l}"
            );
            let count = words[3].parse().expect("a count");
            (words[..3].join(" "), count)
        })
        .collect()
}

#[test]
fn every_curve_maker_is_listed() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    let mut files = Vec::new();
    rust_files(&crates, &mut files);
    let mut found = Rows::new();
    for file in files {
        let name = file.strip_prefix(&crates).unwrap_or(&file);
        let name = name.display().to_string();
        let test = name.contains("/tests/") || name.ends_with("tests.rs");
        if test || !name.contains("/src/") {
            continue;
        }
        let text = std::fs::read_to_string(&file).unwrap_or_default();
        for (function, way) in makers(&text) {
            *found.entry(format!("{name} {function} {way}")).or_default() += 1;
        }
    }
    let listed = listed();
    let missing = found.iter().filter(|(k, n)| listed.get(*k) != Some(*n));
    let missing: Vec<String> = missing.map(|(k, n)| format!("{k} {n}")).collect();
    let stale: Vec<&String> = listed.keys().filter(|k| !found.contains_key(*k)).collect();
    assert!(
        missing.is_empty() && stale.is_empty(),
        "curve_makers.txt lists every function that makes an intersection curve\n\
         not listed:\n{}\nno longer there:\n{stale:#?}",
        missing.join("\n")
    );
}

#[test]
fn planted_makers_are_read() {
    let text = "fn exact_one() {\n    CurveOnSurface {\n        a: P { x: 1 },\n        \
                account: CurveAccount::exact(CurveMethod::Conic, true),\n    }\n}\n\
                fn copy(c: &C) -> CurveOnSurface {\n    CurveOnSurface { a, ..c.clone() }\n}\n";
    let read = makers(text);
    let expected = [("exact_one", "exact"), ("copy", "kept")];
    assert_eq!(read, expected.map(|(f, w)| (f.to_string(), w)));
    let silent = "fn quiet() { CurveOnSurface { a: 1 } }";
    assert_eq!(makers(silent), [("quiet".to_string(), "none")]);
}
