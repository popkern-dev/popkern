//! Structural test: roots are found by `popkern_math::roots`.
//!
//! A quadratic solved where it stands reads its touch off a discriminant,
//! an area that no tolerance measures, and rounds it from squares. The
//! root module has the solver and the two short cuts a round section needs
//! (`half_chord`, `circles_meet`). What gives an inline solver away is the
//! square root of a difference, or a value named a discriminant. Not every
//! one is a solver: a sine from its cosine is not, nor a curvature. Those
//! are listed in `root_solver_register.txt` with their job, a row for each
//! file and how many it has.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

const REGISTER: &str = include_str!("../root_solver_register.txt");

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).expect("readable directory") {
        let path = entry.expect("entry").path();
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        if path.is_dir() {
            if !["tests", "examples", "benches", "target", "popkern-examples"]
                .contains(&name.as_ref())
            {
                rust_files(&path, out);
            }
        } else if name.ends_with(".rs") && !name.contains("_tests") && !name.starts_with("tests") {
            out.push(path);
        }
    }
}

/// `text` without its tests, comments and line breaks.
fn code(text: &str) -> String {
    popkern_lints::production_text(text)
        .lines()
        .map(|line| line.split("//").next().unwrap_or("").trim())
        .collect::<Vec<_>>()
        .join(" ")
}

/// Whether `expression` is a difference: a minus between terms, in no
/// bracket.
fn is_difference(expression: &str) -> bool {
    let mut depth = 0_i32;
    let bytes = expression.as_bytes();
    bytes.iter().enumerate().any(|(i, b)| {
        match b {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        *b == b'-' && depth == 0 && i > 0 && bytes[i - 1] == b' ' && bytes.get(i + 1) == Some(&b' ')
    })
}

/// `text` without a last call to one of `methods`.
fn without_call<'a>(text: &'a str, methods: &[&str]) -> &'a str {
    let text = text.trim_end();
    let Some(open) = text.strip_suffix(')').and_then(|t| t.rfind('(')) else {
        return text;
    };
    methods
        .iter()
        .find_map(|m| text[..open].strip_suffix(m))
        .map_or(text, str::trim_end)
}

/// What stands inside the bracket that ends `text`, when nothing calls it.
fn last_group(text: &str) -> Option<&str> {
    let end = text.strip_suffix(')')?.len();
    let mut depth = 0_i32;
    for (i, c) in text.char_indices().rev() {
        match c {
            ')' => depth += 1,
            '(' => depth -= 1,
            _ => {}
        }
        if depth == 0 {
            let called = text[..i]
                .chars()
                .next_back()
                .is_some_and(|c| c.is_alphanumeric() || c == '_');
            return (!called).then(|| &text[i + 1..end]);
        }
    }
    None
}

/// The values in `text` that a root is taken of though they are
/// differences, and those named discriminants.
fn inline_roots(text: &str) -> Vec<String> {
    let code = code(text);
    let clamps = [".max", ".abs", ".clamp"];
    let mut found = Vec::new();
    for (at, _) in code.match_indices(".sqrt()") {
        let under = without_call(&code[..at], &clamps);
        if let Some(group) = last_group(under).filter(|g| is_difference(g)) {
            found.push(group.to_string());
        }
    }
    for (at, _) in code.match_indices("let ") {
        let rest = &code[at + "let ".len()..];
        let Some((name, rest)) = rest.split_once(" = ") else {
            continue;
        };
        let name = name.trim_start_matches("mut ").trim_end_matches(": f64");
        let plain = name.chars().all(|c| c.is_alphanumeric() || c == '_');
        let Some((value, after)) = rest.split_once(';').filter(|_| plain) else {
            continue;
        };
        let value = without_call(value, &clamps);
        let value = last_group(value)
            .filter(|g| g.len() + 2 == value.len())
            .unwrap_or(value);
        if value.contains('{') || !is_difference(value) {
            continue;
        }
        let named = name.starts_with("disc") || name == "radicand" || name == "radical";
        let rooted = after.match_indices(".sqrt()").any(|(at, _)| {
            let near = at < 1500;
            let under = near.then(|| without_call(&after[..at], &clamps));
            under.and_then(|t| t.strip_suffix(name)).is_some_and(|t| {
                !t.ends_with(|c: char| c.is_alphanumeric() || c == '_' || c == '.')
            })
        });
        if named || rooted {
            found.push(format!("{name} = {value}"));
        }
    }
    found
}

/// The register's rows: how many a file has, and their job.
fn register() -> BTreeMap<String, (usize, String)> {
    REGISTER
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|line| {
            let mut fields = line.splitn(3, ' ');
            let mut field = || fields.next().unwrap_or_default().trim().to_string();
            let (file, count, job) = (field(), field(), field());
            assert!(!job.is_empty(), "no job: {line}");
            (file, (count.parse().expect("a count"), job))
        })
        .collect()
}

#[test]
fn roots_are_found_by_the_root_module() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../crates")
        .canonicalize()
        .expect("crates");
    let mut files = Vec::new();
    rust_files(&crates, &mut files);
    let mut listed = register();
    let mut wrong = Vec::new();
    for path in files {
        let file = path
            .strip_prefix(&crates)
            .expect("a crate file")
            .to_string_lossy()
            .into_owned();
        // The solver itself.
        if file.starts_with("popkern-math/src/roots") {
            continue;
        }
        let found = inline_roots(&std::fs::read_to_string(&path).unwrap_or_default());
        let allowed = listed.remove(&file).map_or(0, |(count, _)| count);
        if found.len() != allowed {
            wrong.push(format!(
                "{file}: {} found, {allowed} listed: {found:#?}",
                found.len()
            ));
        }
    }
    wrong.extend(listed.keys().map(|f| format!("{f}: listed, but gone")));
    assert!(
        wrong.is_empty(),
        "find roots with popkern_math::roots; where the job is another one, \
         give it a row in root_solver_register.txt:\n{}",
        wrong.join("\n")
    );
}

#[test]
fn a_planted_solver_is_found() {
    let planted = "fn f() {\n    let disc = b * b - 4.0 * a * c;\n    if disc < 0.0 {}\n}\n";
    assert_eq!(inline_roots(planted).len(), 1);
    let renamed =
        "fn f() {\n    let q = b * b\n        - a * c;\n    (q.max(0.0).sqrt() - b) / a\n}";
    assert_eq!(inline_roots(renamed).len(), 1);
    let bare = "fn f() { (r * r - h * h).max(0.0).sqrt() }";
    assert_eq!(inline_roots(bare).len(), 1);
    let sums =
        "fn f() { let q = a * a + b * b; q.sqrt() + (x * x + y * y).sqrt() - g(a - b).sqrt() }";
    assert!(inline_roots(sums).is_empty());
}
