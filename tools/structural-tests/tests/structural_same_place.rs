//! Structural test: whether two surfaces are one place is asked of
//! `popkern_core::geometry::same_place` and answered nowhere else.
//!
//! The kernel had nine such tests, with nine distances: ten resolutions at
//! 75% of sixteen points in one, 80% of sixty-four in the next, equal
//! origins in a third, and none at all for two cylinders in a fourth. Two
//! stages of one operation could disagree about one pair of faces.
//!
//! A function that takes two surfaces and answers yes or no under a name
//! that says "same" is such a test. The ones that stay are listed in
//! `same_surface_tests.txt`, each with its reason.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

const HOME: &str = "popkern-core/src/geometry/same_place/";
const NAMES: [&str; 9] = [
    "same",
    "equal",
    "equivalent",
    "coincid",
    "coplanar",
    "match",
    "identical",
    "one_surface",
    "opposite_plane",
];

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

/// The functions of `text` that take two surfaces, or two bodies' faces,
/// and answer yes or no under a name that says "same".
fn same_surface_tests(text: &str) -> Vec<String> {
    let text = text.split("#[cfg(test)]\nmod tests").next().unwrap_or("");
    let mut found = Vec::new();
    for (at, _) in text.match_indices("fn ") {
        let rest = &text[at + "fn ".len()..];
        let Some(head) = rest.split(['{', ';']).next() else {
            continue;
        };
        let name: String = head
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        let Some((taken, given)) = head.rsplit_once("->") else {
            continue;
        };
        let surfaces =
            taken.matches("SurfaceGeometry").count() + taken.matches("SurfaceOnFace").count();
        let faces = taken.matches("(&BRep, FaceHandle)").count();
        if (surfaces >= 2 || faces >= 2)
            && given.contains("bool")
            && NAMES.iter().any(|n| name.contains(n))
        {
            found.push(name);
        }
    }
    found
}

fn listed() -> BTreeSet<(String, String)> {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("same_surface_tests.txt");
    std::fs::read_to_string(file)
        .expect("same_surface_tests.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let mut words = l.splitn(3, ' ');
            let mut word = || words.next().unwrap_or("").to_string();
            let row = (word(), word());
            assert!(!word().trim().is_empty(), "a row without a reason: {l}");
            row
        })
        .collect()
}

#[test]
fn one_place_is_told_in_one_place() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    let crates = crates.canonicalize().expect("crates");
    let mut files = Vec::new();
    rust_files(&crates, &mut files);
    let mut found = BTreeSet::new();
    for file in files {
        let path = file.strip_prefix(&crates).expect("under crates");
        let path = path.to_string_lossy().replace('\\', "/");
        let test = path.ends_with("tests.rs") || path.contains("/tests/");
        if test || !path.contains("/src/") || path.starts_with(HOME) {
            continue;
        }
        let text = std::fs::read_to_string(&file).unwrap_or_default();
        found.extend(
            same_surface_tests(&text)
                .into_iter()
                .map(|f| (path.clone(), f)),
        );
    }
    let listed = listed();
    let new: Vec<_> = found.difference(&listed).collect();
    let gone: Vec<_> = listed.difference(&found).collect();
    assert!(
        new.is_empty(),
        "ask popkern_core::geometry::same_place instead: {new:#?}"
    );
    assert!(gone.is_empty(), "no longer there, drop the row: {gone:#?}");
}

#[test]
fn a_planted_test_is_found() {
    let planted = "fn planes_match(a: &SurfaceGeometry, b: &SurfaceGeometry) -> bool {\n";
    assert_eq!(same_surface_tests(planted), ["planes_match"]);
    let other = "fn planes_cross(a: &SurfaceGeometry, b: &SurfaceGeometry) -> bool {\n";
    assert!(same_surface_tests(other).is_empty());
}
