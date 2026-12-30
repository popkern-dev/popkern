//! Structural test: testing a kind by hand is a ratchet that only falls
//! (docs/architecture/fallback-ladders.md §7; foundations-first plan §2,
//! "Dispatch on kinds, not ladders of ifs").
//!
//! Where the case depends on what kinds of things meet, it is a `match`
//! whose every cell is a solver, a named decline or a named
//! out-of-scope, so a new kind does not compile until each case says
//! what it does with it. This test counts, per crate, the library places
//! that ask for one kind of a shared kind enum instead: `if let` or
//! `while let` on a variant, `matches!`, `==` and `!=` on one, and a
//! wildcard arm in a `match` over the kinds. One such place is not
//! always wrong (a query about cylinders is about cylinders); the count
//! is the work-list each area of the plan brings down where it replaces
//! special cases. A crate's count may only fall: lower its baseline
//! entry when it does.

use std::collections::BTreeMap;
use std::path::Path;

/// The kind enums: what an operation's cases divide on.
const KINDS: [&str; 14] = [
    "SurfaceGeometry",
    "CurveGeometry",
    "BodyKind",
    "RegionKind",
    "SurfaceContactKind",
    "ContactKind",
    "Defect",
    "BoolOperation",
    "SheetOperationKind",
    "SetExpr",
    "VertexBlendClassification",
    "ApexCornerKind",
    "CapKind",
    "CornerConstruction",
];

fn workspace_root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// Whether `text` holds a variant path of a kind enum (`BodyKind::`),
/// the enum's name a whole word.
fn names_a_kind(text: &str) -> bool {
    KINDS.iter().any(|k| {
        text.match_indices(k).any(|(i, _)| {
            let before = text[..i].chars().next_back();
            let after = &text[i + k.len()..];
            !before.is_some_and(|c| c.is_alphanumeric() || c == '_')
                && after
                    .strip_prefix("::")
                    .is_some_and(|r| r.starts_with(|c: char| c.is_uppercase()))
        })
    })
}

/// `text` without comments and string literals.
fn code_only(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for line in popkern_lints::production_text(text).lines() {
        let mut quoted = false;
        let mut escaped = false;
        let mut chars = line.chars().peekable();
        while let Some(c) = chars.next() {
            if quoted {
                quoted = escaped || c != '"';
                escaped = c == '\\' && !escaped;
                continue;
            }
            match c {
                '/' if chars.peek() == Some(&'/') => break,
                // A quote character literal opens no string.
                '\'' if chars.peek() == Some(&'"') => {
                    chars.next();
                    chars.next();
                }
                '"' => quoted = true,
                _ => out.push(c),
            }
        }
        out.push('\n');
    }
    out
}

/// The text from `at` to the end of the bracket it opens (`at` just past
/// the opening one).
fn bracketed(text: &str, at: usize) -> &str {
    let mut depth = 1i32;
    for (i, c) in text[at..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if depth == 0 {
            return &text[at..at + i];
        }
    }
    &text[at..]
}

/// The patterns of a `match` body: what stands before each `=>` of its
/// own arms.
fn arm_patterns(body: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut current = String::new();
    let mut in_pattern = true;
    let mut chars = body.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                // A braced arm body ends without a comma.
                if c == '}' && depth == 0 && !in_pattern {
                    in_pattern = true;
                    current.clear();
                    continue;
                }
            }
            ',' if depth == 0 => {
                in_pattern = true;
                current.clear();
                continue;
            }
            '=' if depth == 0 && in_pattern && chars.peek() == Some(&'>') => {
                chars.next();
                out.push(current.trim().to_string());
                current.clear();
                in_pattern = false;
                continue;
            }
            _ => {}
        }
        if in_pattern {
            current.push(c);
        }
    }
    out
}

/// How often `text` tests one kind by hand.
fn count(text: &str) -> usize {
    let code = code_only(text);
    let mut n = 0;
    // `if let PATTERN =`: the pattern alone.
    for (i, _) in code.match_indices("let ") {
        let before = code[..i].trim_end();
        let conditional =
            before.ends_with("if") || before.ends_with("while") || before.ends_with("&&");
        let rest = &code[i + 4..];
        let end = rest.find(" = ").unwrap_or(0);
        if conditional && names_a_kind(&rest[..end]) {
            n += 1;
        }
    }
    for (i, call) in code.match_indices("matches!(") {
        if names_a_kind(bracketed(&code, i + call.len())) {
            n += 1;
        }
    }
    for op in ["== ", "!= "] {
        for (i, _) in code.match_indices(op) {
            let rest = code[i + op.len()..].trim_start();
            let word: String = rest
                .chars()
                .take_while(|c| c.is_alphanumeric() || matches!(c, '_' | ':'))
                .collect();
            if names_a_kind(&word) {
                n += 1;
            }
        }
    }
    for (i, word) in code.match_indices("match ") {
        if code[..i]
            .chars()
            .next_back()
            .is_some_and(|c| c.is_alphanumeric() || c == '_')
        {
            continue;
        }
        let rest = i + word.len();
        let Some(open) = code[rest..].find('{') else {
            continue;
        };
        let patterns = arm_patterns(bracketed(&code, rest + open + 1));
        let wildcard = |p: &String| p == "_" || p.starts_with("_ if");
        if patterns.iter().any(|p| names_a_kind(p)) && patterns.iter().any(wildcard) {
            n += 1;
        }
    }
    n
}

fn counts() -> BTreeMap<String, usize> {
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    for (file, n) in counts_by_file() {
        let krate = file.split('/').nth(1).unwrap_or("").to_string();
        *out.entry(krate).or_default() += n;
    }
    out
}

/// The hand tests of each library file that has any.
fn counts_by_file() -> BTreeMap<String, usize> {
    let root = workspace_root();
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    for file in popkern_lints::find_rs_files(&root.join("crates")) {
        let rel = file
            .strip_prefix(&root)
            .expect("under root")
            .to_string_lossy()
            .replace('\\', "/");
        let name = rel.rsplit('/').next().unwrap_or("");
        let library = rel.contains("/src/")
            && !rel.contains("/tests/")
            && !rel.contains("/integration_tests")
            && !name.contains("_tests")
            && !name.starts_with("tests_")
            && !name.contains("test_helpers")
            && name != "tests.rs";
        if !library {
            continue;
        }
        let n = count(&std::fs::read_to_string(&file).unwrap_or_default());
        if n > 0 {
            out.insert(rel, n);
        }
    }
    out
}

fn baseline_path() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("kind_dispatch_baseline.txt")
}

fn baseline() -> BTreeMap<String, usize> {
    std::fs::read_to_string(baseline_path())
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
fn hand_tests_on_a_kind_only_fall() {
    let base = baseline();
    let now = counts();
    let mut problems = Vec::new();
    for (krate, n) in &now {
        let b = base.get(krate).copied().unwrap_or(0);
        if *n > b {
            problems.push(format!(
                "{krate}: {n} hand tests on a kind, baseline {b}: write the case as a `match` \
                 with every kind in it and no wildcard arm"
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
        "{} kind-dispatch ratchet problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

/// Its own failing state: each hand form counts once; an exhaustive
/// match, a match over something else, a comment, a string and a test
/// module do not.
#[test]
fn the_ratchet_sees_each_hand_form_and_skips_the_rest() {
    let counted = "fn f(s: &SurfaceGeometry, k: BodyKind) -> bool {\n\
        if let SurfaceGeometry::Plane { .. } = s { return true; }\n\
        if k == BodyKind::Solid && let Some(CurveGeometry::Line { .. }) = c() { return true; }\n\
        let a = matches!(\n    s,\n    SurfaceGeometry::Sphere { .. }\n);\n\
        match (s, k) {\n    (SurfaceGeometry::Plane { .. }, _) => { g(1, 2) }\n    _ => false,\n}\n}\n";
    assert_eq!(count(counted), 5);
    let skipped = "fn f(k: BodyKind) -> bool {\n\
        // if k == BodyKind::Solid\n\
        let s = \"== BodyKind::Solid\";\n\
        let v = BodyKind::Solid;\n\
        match k { BodyKind::Solid => match n { 1 => true, _ => false }, BodyKind::Sheet => false }\n}\n\
        #[cfg(test)]\nmod tests {\n    fn t(k: BodyKind) -> bool { k == BodyKind::Solid }\n}\n";
    assert_eq!(count(skipped), 0);
}

/// The hand tests that stay, with why each is harmless
/// (`kind_tests_kept.txt`: `file count reason`), are the code's: a file
/// listed holds that many.
#[test]
fn kept_hand_tests_are_the_ones_listed() {
    let path = workspace_root().join("tools/structural-tests/kind_tests_kept.txt");
    let now = counts_by_file();
    let mut problems = Vec::new();
    for row in std::fs::read_to_string(path).expect("the list").lines() {
        if row.starts_with('#') || row.is_empty() {
            continue;
        }
        let mut words = row.splitn(3, ' ');
        let (file, n) = (words.next().unwrap_or(""), words.next().unwrap_or(""));
        let found = now.get(file).copied().unwrap_or(0);
        if n.parse() != Ok(found) {
            problems.push(format!("{file}: {found} hand tests, the list says {n}"));
        }
        if words.next().is_none_or(|reason| reason.len() < 20) {
            problems.push(format!("{file}: no reason"));
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Code whose hand tests are all listed: booleans and what they meet in.
const ALL_LISTED: [&str; 3] = [
    "crates/popkern-bool/src/",
    "crates/popkern-core/src/geometry/intersection/",
    "crates/popkern-core/src/geometry/edge_triple/",
];

/// A file of [`ALL_LISTED`] with a hand test has its row, so a new one fails
/// here until it is a whole `match` or says why it is none.
#[test]
fn booleans_and_intersections_leave_no_hand_test_unlisted() {
    let path = workspace_root().join("tools/structural-tests/kind_tests_kept.txt");
    let list = std::fs::read_to_string(path).expect("the list");
    let listed: Vec<&str> = list
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| l.split(' ').next())
        .collect();
    let missing: Vec<String> = counts_by_file()
        .into_iter()
        .filter(|(file, _)| ALL_LISTED.iter().any(|at| file.starts_with(at)))
        .filter(|(file, _)| !listed.contains(&file.as_str()))
        .map(|(file, n)| format!("{file}: {n} hand test(s) on a kind, not listed"))
        .collect();
    assert!(missing.is_empty(), "{}", missing.join("\n"));
}

/// Writes the current counts as the baseline:
/// `KIND_DISPATCH_WRITE=1 cargo test -p popkern-structural-tests --test structural_kind_dispatch`.
#[test]
fn write_baseline_when_asked() {
    if std::env::var("KIND_DISPATCH_WRITE").is_err() {
        return;
    }
    let now = counts();
    let total: usize = now.values().sum();
    let mut text = String::from(
        "# Kind-dispatch RATCHET baseline: per crate, library places testing\n\
         # one kind by hand (structural_kind_dispatch.rs) where an exhaustive\n\
         # match would make each case say what it does. Only ever lowered; each\n\
         # area of the foundations plan works its crates down.\n",
    );
    for (k, n) in &now {
        text.push_str(&format!("{k} {n}\n"));
    }
    text.push_str(&format!("# total {total}\n"));
    std::fs::write(baseline_path(), text).expect("write");
}
