//! Structural test: no angle is read by an arccosine where one near zero or
//! a half turn counts.
//!
//! An arccosine loses half its digits there: a revolved ball's seam stopped
//! 2e-8 of a radian short of its pole, no reader took the end for the pole,
//! and the whole face read as empty. A sphere's latitude is
//! `sphere_eval::colatitude`, an angle between vectors `Vec3::angle_to`.
//! What still takes an arccosine or an arcsine where surfaces are met, cut
//! or made is listed in `arccosine_register.txt` with its reason, a row for
//! each file and how many it has.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

const REGISTER: &str = include_str!("../arccosine_register.txt");
const READ: [&str; 3] = [
    "popkern-core/src/geometry",
    "popkern-bool/src",
    "popkern-sweep/src",
];

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).expect("readable directory") {
        let path = entry.expect("entry").path();
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        if path.is_dir() {
            rust_files(&path, out);
        } else if name.ends_with(".rs") && !name.contains("_tests") && !name.starts_with("tests") {
            out.push(path);
        }
    }
}

fn arccosines(text: &str) -> usize {
    popkern_lints::production_text(text)
        .lines()
        .map(|line| line.split("//").next().unwrap_or(""))
        .map(|line| line.matches(".pacos()").count() + line.matches(".pasin()").count())
        .sum()
}

#[test]
fn every_arccosine_says_why() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    let mut files = Vec::new();
    for dir in READ {
        rust_files(&crates.join(dir), &mut files);
    }
    let found: BTreeMap<String, usize> = files
        .iter()
        .filter_map(|path| {
            let count = arccosines(&std::fs::read_to_string(path).expect("source"));
            let name = path.strip_prefix(&crates).expect("under crates");
            (count > 0).then(|| (name.to_string_lossy().into_owned(), count))
        })
        .collect();
    let listed: BTreeMap<String, usize> = REGISTER
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|line| {
            let mut words = line.splitn(3, ' ');
            let (file, count) = (words.next().expect("file"), words.next().expect("count"));
            assert!(
                words.next().is_some_and(|why| why.len() > 10),
                "{file} gives no reason"
            );
            (file.to_owned(), count.parse().expect("a count"))
        })
        .collect();
    assert_eq!(
        found, listed,
        "an angle is atan2 (`Vec3::angle_to`, `sphere_eval::colatitude`), or listed with why not"
    );
}

#[test]
fn both_functions_are_seen_and_comments_are_not() {
    assert_eq!(
        arccosines("let a = c.pacos(); // b.pacos()\nlet b = s.pasin();"),
        2
    );
}
