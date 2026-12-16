//! Structural ratchet: strings in error types
//! (`docs/architecture/decision-records.md` §7, FD1's second half).
//!
//! An error carries its evidence as data (handles, points, typed
//! causes), not as formatted text a caller can only print. Per crate,
//! inside every enum deriving `Error`, this counts tuple fields that are
//! a bare `String` (`Failed(String)`) and named fields of type `String`
//! (`Declined { reason: String }`). The counts are held at
//! `error_strings_baseline.txt` exactly: a crate past its entry fails
//! (type the new evidence), and a crate under it fails until its entry
//! is lowered, so the baseline only falls. Each area of the
//! foundations plan lowers its own crates' counts.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// `text` without comments and with every string and char literal
/// emptied, so braces in `#[error("{x}")]` do not count as nesting.
fn code_only(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '/' if chars.peek() == Some(&'/') => {
                for n in chars.by_ref() {
                    if n == '\n' {
                        out.push('\n');
                        break;
                    }
                }
            }
            '"' => {
                out.push('"');
                while let Some(n) = chars.next() {
                    match n {
                        '\\' => {
                            chars.next();
                        }
                        '"' => break,
                        _ => {}
                    }
                }
                out.push('"');
            }
            '\'' => {
                // A char literal ('{', '\n') or a lifetime ('a).
                let mut look = chars.clone();
                let first = look.next();
                let second = look.next();
                let is_char = matches!((first, second), (Some('\\'), _) | (Some(_), Some('\'')));
                if is_char {
                    while let Some(n) = chars.next() {
                        if n == '\'' {
                            break;
                        }
                        if n == '\\' {
                            chars.next();
                        }
                    }
                    out.push_str("' '");
                } else {
                    out.push('\'');
                }
            }
            _ => out.push(c),
        }
    }
    out
}

/// Split `s` at top-level commas (outside `<>`, `()`, `[]`, `{}`).
fn top_level_items(s: &str) -> Vec<String> {
    let mut items = Vec::new();
    let mut depth = 0i32;
    let mut current = String::new();
    for c in s.chars() {
        match c {
            '<' | '(' | '[' | '{' => depth += 1,
            '>' | ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                items.push(std::mem::take(&mut current));
                continue;
            }
            _ => {}
        }
        current.push(c);
    }
    items.push(current);
    items
}

/// A field's type with its attributes and visibility removed.
fn field_type(item: &str) -> String {
    let mut s = item.trim();
    while s.starts_with("#[") {
        let mut depth = 0;
        let mut end = s.len();
        for (i, c) in s.char_indices() {
            match c {
                '[' => depth += 1,
                ']' => {
                    depth -= 1;
                    if depth == 0 {
                        end = i + 1;
                        break;
                    }
                }
                _ => {}
            }
        }
        s = s[end..].trim_start();
    }
    s.strip_prefix("pub ").unwrap_or(s).trim().to_string()
}

/// Bare `String` fields inside the enums deriving `Error` in `text`.
fn count(text: &str) -> usize {
    let code = code_only(text);
    let mut n = 0;
    let mut from = 0;
    while let Some(at) = code[from..].find("#[derive(") {
        let start = from + at;
        from = start + 1;
        let close = code[start..].find(')').map_or(code.len(), |e| start + e);
        let derives = &code[start..close];
        if !derives
            .split(|c: char| !(c.is_alphanumeric() || c == '_'))
            .any(|t| t == "Error")
        {
            continue;
        }
        // The item the derive annotates: the next `struct` or `enum`.
        let rest = &code[close..];
        let Some(enum_at) = rest.find("enum ") else {
            continue;
        };
        if rest.find("struct ").is_some_and(|s| s < enum_at) || rest[..enum_at].contains(';') {
            continue;
        }
        let Some(open) = rest[enum_at..].find('{').map(|o| close + enum_at + o) else {
            continue;
        };
        let mut depth = 0;
        let mut end = code.len();
        for (i, c) in code[open..].char_indices() {
            match c {
                '{' => depth += 1,
                '}' => {
                    depth -= 1;
                    if depth == 0 {
                        end = open + i;
                        break;
                    }
                }
                _ => {}
            }
        }
        let body = &code[open + 1..end];
        for variant in top_level_items(body) {
            let v = field_type(&variant);
            // A tuple variant when its first bracket is `(`: a struct
            // variant's fields may hold tuples (`faces: (A, B)`).
            let paren = v.find('(');
            let brace = v.find('{');
            let tuple = match (paren, brace) {
                (Some(p), Some(b)) => p < b,
                (Some(_), None) => true,
                _ => false,
            };
            let fields = if let (true, Some(i)) = (tuple, paren) {
                let inner = &v[i + 1..v.rfind(')').unwrap_or(v.len())];
                top_level_items(inner)
                    .iter()
                    .map(|f| field_type(f))
                    .collect::<Vec<_>>()
            } else if let Some(i) = v.find('{') {
                let inner = &v[i + 1..v.rfind('}').unwrap_or(v.len())];
                top_level_items(inner)
                    .iter()
                    .filter_map(|f| f.split_once(':').map(|(_, t)| field_type(t)))
                    .collect()
            } else {
                Vec::new()
            };
            n += fields.iter().filter(|t| *t == "String").count();
        }
        from = end;
    }
    n
}

/// Per crate, the strings in its library code's error enums.
fn counts(root: &Path) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for file in popkern_lints::find_rs_files(&root.join("crates")) {
        let rel = file
            .strip_prefix(root)
            .expect("under root")
            .to_string_lossy()
            .replace('\\', "/");
        if !rel.contains("/src/") || rel.ends_with("_tests.rs") || rel.ends_with("/tests.rs") {
            continue;
        }
        let n = count(&std::fs::read_to_string(&file).unwrap_or_default());
        if n > 0 {
            let krate = rel.split('/').nth(1).unwrap_or("").to_string();
            *out.entry(krate).or_insert(0) += n;
        }
    }
    out
}

fn baseline() -> BTreeMap<String, usize> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("error_strings_baseline.txt");
    std::fs::read_to_string(&path)
        .unwrap_or_default()
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let (krate, n) = l.rsplit_once(' ').expect("`crate count`");
            (krate.to_string(), n.parse().expect("count"))
        })
        .collect()
}

#[test]
fn strings_in_error_types_only_fall() {
    let now = counts(&workspace_root());
    let base = baseline();
    let mut problems = Vec::new();
    for (krate, n) in &now {
        let b = base.get(krate).copied().unwrap_or(0);
        if *n > b {
            problems.push(format!(
                "{krate}: {n} strings in error types, baseline {b}: carry the evidence typed"
            ));
        }
    }
    for (krate, b) in &base {
        let n = now.get(krate).copied().unwrap_or(0);
        if n < *b {
            problems.push(format!(
                "{krate}: down to {n} from {b}: lower its baseline entry (delete it at 0)"
            ));
        }
    }
    let table: Vec<String> = now.iter().map(|(k, n)| format!("{k} {n}")).collect();
    assert!(
        problems.is_empty(),
        "{}\ncurrent counts:\n{}",
        problems.join("\n"),
        table.join("\n")
    );
}

/// The counter's own failing state: each bare `String` field of an error
/// enum counts once, a struct variant holding a tuple field included;
/// typed fields, other enums, structs, `Option<String>` and strings in
/// `#[error]` attributes do not.
#[test]
fn the_counter_sees_bare_strings_in_error_enums_only() {
    let text = r#"
#[derive(Debug, Clone, thiserror::Error)]
pub enum PlantedError {
    #[error("failed: {0} {x}")]
    Failed(String),
    #[error("declined {reason}")]
    Declined { reason: String, at: usize },
    #[error("typed")]
    Typed { cause: Box<PlantedError>, note: Option<String> },
    #[error("two")]
    Two(#[source] std::io::Error, String),
    #[error("pair")]
    Pair { faces: (usize, usize), reason: String },
}

#[derive(Debug)]
pub enum NotAnError {
    Text(String),
}

#[derive(Debug, thiserror::Error)]
#[error("{message}")]
pub struct StructError {
    message: String,
}
"#;
    assert_eq!(count(text), 4);
}
