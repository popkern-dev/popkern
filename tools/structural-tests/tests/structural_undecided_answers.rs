//! Structural test: an undecided answer is never lost silently
//! (AGENTS.md, "An undecided answer is an answer"; the answer type is
//! `popkern_core::answer::Answer`).
//!
//! Two tables hold the rule:
//!
//! - `undecided_audit.txt` lists every place in the kernel crates where
//!   an unknown can be lost, by file and function, each with what it is:
//!   `harmless` or `data` with its reason, `fillets` (popkern-blend
//!   only: cleared by the fillet rebuild, PK-1430), or `open`. The table
//!   and the code must match exactly, so a new site shows as a missing
//!   row. `open_limit` and `fillets_limit` are the open and fillet rows'
//!   counts, exact, and only fall.
//! - `assumption_register.txt` lists every deliberate assumption
//!   (`Assumption::registered("name")`), with why it cannot change a
//!   shape.
//!
//! The kinds of site:
//!
//! - `bool_default`: `.unwrap_or(true)`, `.map_or(false, ..)`,
//!   `Undecided(_) => true`;
//! - `number_default`: the same with a float literal or an `f64`
//!   constant;
//! - `class_default`: the same with a classification;
//! - `option_bool`: a function returning `Option<bool>`;
//! - `bail`: a function returning `bool` that reads geometry and answers
//!   `true` or `false` where a step of it gave nothing
//!   (`else { return false; }`, `Err(_) => false`, `is_some_and`);
//! - `nearer`: two distances compared (`p.distance_to(&a) <=
//!   p.distance_to(&b)`), which picks a side where they tie. Which way a
//!   fin runs its edge's curve is `BRep::fin_along_curve`'s alone;
//! - `known_only`: an answer compared with one known value (`==
//!   Answer::Known(true)`), which reads an undecided one as the other.
//!
//! The scan is of text, so it lists harmless places too; the table says
//! why they are.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

/// The crates whose decisions make shapes. The surfaces over them
/// (scripts, servers, viewers, the analysis solver) take defaults for
/// arguments, not for decisions.
const KERNEL_CRATES: &[&str] = &[
    "assembly",
    "blend",
    "bool",
    "constraint",
    "core",
    "draft",
    "fastener",
    "generative",
    "hinge",
    "history",
    "io",
    "math",
    "measure",
    "mesh",
    "part",
    "shell",
    "sketch",
    "sweep",
];

/// Names in a body that say it reads geometry.
const GEOMETRY: &[&str] = &[
    "closest_point",
    "project_point",
    "project_to",
    "normalized()",
    "normal_at",
    "folded_normal",
    "containment",
    "point_in_",
    ".surface",
    ".curve",
    ".pcurve",
    "intersect",
    "parameter_range",
];

/// `(file, function, kind)`: how many.
type Sites = BTreeMap<(String, String, &'static str), usize>;

fn structural_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn crates_dir() -> PathBuf {
    structural_dir()
        .join("../../crates")
        .canonicalize()
        .expect("crates")
}

/// `text` without comments, its literals emptied and its white space
/// collapsed; code from the first `#[cfg(test)]` on left out.
fn code_only(text: &str) -> String {
    let text = text.split("#[cfg(test)]").next().unwrap_or(text);
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    let push = |out: &mut String, c: char| {
        if c.is_whitespace() {
            if !out.ends_with(' ') {
                out.push(' ');
            }
        } else {
            out.push(c);
        }
    };
    while let Some(c) = chars.next() {
        match c {
            '/' if chars.peek() == Some(&'/') => {
                for n in chars.by_ref() {
                    if n == '\n' {
                        break;
                    }
                }
                push(&mut out, ' ');
            }
            '"' => {
                while let Some(n) = chars.next() {
                    match n {
                        '\\' => {
                            chars.next();
                        }
                        '"' => break,
                        _ => {}
                    }
                }
                out.push_str("\"\"");
            }
            '\'' => {
                let mut look = chars.clone();
                let (a, b) = (look.next(), look.next());
                if a == Some('\\') || b == Some('\'') {
                    if chars.next() == Some('\\') {
                        chars.next();
                    }
                    for n in chars.by_ref() {
                        if n == '\'' {
                            break;
                        }
                    }
                } else {
                    out.push('\'');
                }
            }
            _ => push(&mut out, c),
        }
    }
    out
}

fn is_ident(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// What a default `arg` (text after the opening parenthesis or arrow)
/// stands for, if it is one of the kinds.
fn default_kind(arg: &str) -> Option<&'static str> {
    let arg = arg.trim_start();
    let end = arg.find([',', ')', '}', ';']).unwrap_or(arg.len());
    let word = arg[..end].trim();
    if word == "true" || word == "false" {
        return Some("bool_default");
    }
    let tail = word.rsplit("::").next().unwrap_or(word);
    if matches!(
        tail,
        "INFINITY" | "NEG_INFINITY" | "MAX" | "MIN" | "NAN" | "EPSILON"
    ) && word.contains("f64")
    {
        return Some("number_default");
    }
    let digits = word.strip_prefix('-').unwrap_or(word);
    if digits.starts_with(|c: char| c.is_ascii_digit())
        && digits.contains(['.', 'e'])
        && digits.trim_end_matches("_f64").parse::<f64>().is_ok()
    {
        return Some("number_default");
    }
    if word.contains("Classif") && word.contains("::") {
        return Some("class_default");
    }
    None
}

/// One function: its name, return type and body.
struct Function<'a> {
    name: &'a str,
    returns: &'a str,
    body: &'a str,
    /// Where it starts and ends in the text.
    span: (usize, usize),
}

/// Every function with a body in `code`.
fn functions(code: &str) -> Vec<Function<'_>> {
    let mut out = Vec::new();
    for (at, _) in code.match_indices("fn ") {
        if code[..at].ends_with(is_ident) {
            continue;
        }
        let name_at = at + 3;
        let name_len = code[name_at..].find(|c| !is_ident(c)).unwrap_or(0);
        if name_len == 0 {
            continue;
        }
        // The body's brace: the first outside brackets; `;` first is a
        // declaration.
        let (mut depth, mut open) = (0i32, None);
        for (i, c) in code[name_at + name_len..].char_indices() {
            match c {
                '(' | '[' => depth += 1,
                ')' | ']' => depth -= 1,
                ';' if depth == 0 => break,
                '{' if depth == 0 => {
                    open = Some(name_at + name_len + i);
                    break;
                }
                _ => {}
            }
        }
        let Some(open) = open else { continue };
        let mut depth = 0;
        let mut close = code.len();
        for (i, c) in code[open..].char_indices() {
            match c {
                '{' => depth += 1,
                '}' => {
                    depth -= 1;
                    if depth == 0 {
                        close = open + i;
                        break;
                    }
                }
                _ => {}
            }
        }
        let head = &code[name_at + name_len..open];
        // The return type follows the last `) ->` of the head.
        let returns = head.rfind(") ->").map_or("", |i| {
            let r = &head[i + 4..];
            r.split(" where ").next().unwrap_or(r).trim()
        });
        out.push(Function {
            name: &code[name_at..name_at + name_len],
            returns,
            body: &code[open..close],
            span: (at, close),
        });
    }
    out
}

/// Whether a body answers `true` or `false` where a step gave nothing.
fn bails(body: &str) -> bool {
    [
        "else { return false; }",
        "else { return true; }",
        "Err(_) => false",
        "Err(_) => true",
        "Err(_) => return false",
        "Err(_) => return true",
        "None => false",
        "None => true",
        "None => return false",
        "None => return true",
        ".unwrap_or(false)",
        ".unwrap_or(true)",
        ".map_or(false",
        ".map_or(true",
        "is_some_and(",
        "is_ok_and(",
        "is_none_or(",
    ]
    .iter()
    .any(|p| body.contains(p))
}

/// The text after the bracket closing the one `text` starts inside.
fn after_close(text: &str) -> &str {
    let mut depth = 1;
    for (i, c) in text.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return &text[i + 1..];
                }
            }
            _ => {}
        }
    }
    ""
}

/// Whether a `distance_to(` whose arguments `rest` starts with is
/// compared with another distance.
fn compares_distances(rest: &str) -> bool {
    let tail = after_close(rest).trim_start();
    let Some(other) = tail.strip_prefix("<=").or_else(|| tail.strip_prefix('<')) else {
        return false;
    };
    let other = other.trim_start();
    let end = other
        .find(|c: char| !(is_ident(c) || matches!(c, '.' | '[' | ']' | ' ')))
        .unwrap_or(other.len());
    other[end..].starts_with('(') && other[..end].ends_with(".distance_to")
}

/// The sites of one file's text.
fn sites_of(file: &str, text: &str, out: &mut Sites) {
    let code = code_only(text);
    let functions = functions(&code);
    let mut add = |name: &str, kind| {
        *out.entry((file.to_string(), name.to_string(), kind))
            .or_insert(0) += 1;
    };
    for needle in [
        ".unwrap_or(",
        ".map_or(",
        "Undecided(_) =>",
        ".distance_to(",
        "= Answer::Known(",
    ] {
        for (i, _) in code.match_indices(needle) {
            let rest = &code[i + needle.len()..];
            let kind = if needle == ".distance_to(" {
                compares_distances(rest).then_some("nearer")
            } else if needle == "= Answer::Known(" {
                matches!(code[..i].chars().last(), Some('=' | '!')).then_some("known_only")
            } else {
                default_kind(rest)
            };
            if let Some(kind) = kind {
                // The innermost function holding it.
                let name = functions
                    .iter()
                    .filter(|f| f.span.0 <= i && i < f.span.1)
                    .max_by_key(|f| f.span.0)
                    .map_or("-", |f| f.name);
                add(name, kind);
            }
        }
    }
    for f in &functions {
        if f.returns == "Option<bool>" {
            add(f.name, "option_bool");
        }
        if f.returns == "bool" && bails(f.body) && GEOMETRY.iter().any(|g| f.body.contains(g)) {
            add(f.name, "bail");
        }
    }
}

/// Library sources of the kernel crates: `(file relative to crates/, text)`.
fn sources() -> Vec<(String, String)> {
    let root = crates_dir();
    popkern_lints::find_rs_files(&root)
        .into_iter()
        .filter_map(|p| {
            let rel = p
                .strip_prefix(&root)
                .ok()?
                .to_string_lossy()
                .replace('\\', "/");
            let krate = rel.strip_prefix("popkern-")?.split('/').next()?;
            (KERNEL_CRATES.contains(&krate)
                && rel.contains("/src/")
                && !rel.contains("_tests")
                && !rel.contains("test_helpers")
                && !rel.contains("/tests"))
            .then(|| Some((rel.clone(), std::fs::read_to_string(&p).ok()?)))?
        })
        .collect()
}

fn scan() -> Sites {
    let mut out = Sites::new();
    for (file, text) in sources() {
        sites_of(&file, &text, &mut out);
    }
    out
}

/// One audit row: how many sites, what they are, and why.
struct Row {
    count: usize,
    is: String,
    why: String,
}

/// The audit table: its limits and rows by `file function kind`.
fn table(text: &str) -> (BTreeMap<String, usize>, BTreeMap<String, Row>) {
    let (mut limits, mut rows) = (BTreeMap::new(), BTreeMap::new());
    for line in text.lines().map(str::trim) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut w = line.splitn(6, ' ');
        let mut next = || w.next().unwrap_or("").to_string();
        let first = next();
        if first.ends_with("_limit") {
            limits.insert(first, next().parse().expect("a limit's count"));
            continue;
        }
        let key = format!("{first} {} {}", next(), next());
        let count = next()
            .parse()
            .unwrap_or_else(|_| panic!("audit row `{line}`: `file function kind count is reason`"));
        let row = Row {
            count,
            is: next(),
            why: next(),
        };
        assert!(rows.insert(key, row).is_none(), "audit row twice: {line}");
    }
    (limits, rows)
}

/// What is wrong between the sites and the table.
fn problems(
    sites: &Sites,
    limits: &BTreeMap<String, usize>,
    rows: &BTreeMap<String, Row>,
) -> Vec<String> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    let mut counts: BTreeMap<&str, usize> = BTreeMap::from([("open", 0), ("fillets", 0)]);
    for ((file, name, kind), n) in sites {
        let key = format!("{file} {name} {kind}");
        match rows.get(&key) {
            None => out.push(format!("no row: {key} {n} open")),
            Some(row) if row.count != *n => {
                out.push(format!("{n} in the code, {} in its row: {key}", row.count));
            }
            Some(_) => {}
        }
        seen.insert(key);
    }
    for (key, row) in rows {
        if !seen.contains(key) {
            out.push(format!("no such site, delete its row: {key}"));
        }
        match row.is.as_str() {
            "harmless" | "data" if row.why.len() < 8 => {
                out.push(format!("a {} row says why: {key}", row.is));
            }
            "harmless" | "data" => {}
            "fillets" if !key.starts_with("popkern-blend/") => {
                out.push(format!(
                    "only popkern-blend rows wait for the fillets: {key}"
                ));
            }
            is @ ("open" | "fillets") => *counts.get_mut(is).expect("counted") += 1,
            other => out.push(format!(
                "a row is open, harmless, data or fillets, not `{other}`: {key}"
            )),
        }
    }
    for (is, n) in counts {
        let limit = limits.get(&format!("{is}_limit")).copied().unwrap_or(0);
        if n > limit {
            out.push(format!("{n} {is} rows, {is}_limit {limit}: it only falls"));
        } else if n < limit {
            out.push(format!("{n} {is} rows: lower {is}_limit from {limit}"));
        }
    }
    out
}

#[test]
fn every_place_an_unknown_can_be_lost_has_its_row() {
    let text = std::fs::read_to_string(structural_dir().join("undecided_audit.txt"))
        .expect("undecided_audit.txt");
    let (limits, rows) = table(&text);
    let found = problems(&scan(), &limits, &rows);
    assert!(
        found.is_empty(),
        "an undecided answer is asked again, passed on, declined or assumed \
         (popkern_core::answer), never defaulted; undecided_audit.txt lists what is left:\n{}",
        found.join("\n")
    );
}

/// Every `Assumption::registered("name")` in library code.
fn assumptions(sources: &[(String, String)]) -> BTreeSet<String> {
    const NEEDLE: &str = "Assumption::registered(\"";
    let mut out = BTreeSet::new();
    for (_, text) in sources {
        let text = text.split("#[cfg(test)]").next().unwrap_or(text);
        for (i, _) in text.match_indices(NEEDLE) {
            let rest = &text[i + NEEDLE.len()..];
            out.insert(rest[..rest.find('"').unwrap_or(0)].to_string());
        }
    }
    out
}

/// The register's names: `name: why it cannot change a shape`.
fn registered(text: &str) -> BTreeSet<String> {
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with(['#', ' ']))
        .map(|l| {
            let (name, why) = l.split_once(": ").expect("`name: why`");
            assert!(why.len() > 20, "assumption `{name}` says why");
            name.to_string()
        })
        .collect()
}

#[test]
fn every_assumption_is_registered() {
    let text = std::fs::read_to_string(structural_dir().join("assumption_register.txt"))
        .expect("assumption_register.txt");
    assert_eq!(
        assumptions(&sources()),
        registered(&text),
        "the assumptions in the code (left) and in assumption_register.txt (right)"
    );
}

/// A planted silent default of each kind is a missing row, a planted
/// assumption an unregistered name, and a reasoned row is accepted.
#[test]
fn planted_silent_defaults_and_assumptions_are_seen() {
    let text = r#"
        // let quiet = x.unwrap_or(true); in a comment
        fn side(b: &B) -> bool {
            let Some(p) = b.closest_point() else { return false; };
            p.sense().unwrap_or(true)
        }
        fn gap(b: &B) -> f64 { b.gap().unwrap_or(f64::INFINITY) + b.g().map_or(0.0, |g| g) }
        fn class(b: &B) -> Class { b.class().unwrap_or(Classification::Outside) }
        fn maybe<F: Fn(f64) -> bool>(f: F) -> Option<bool> { match ask() {
            Answer::Undecided(_) => false,
            Answer::Known(k) => k, }.into() }
        fn near(p: P, a: P, b: P) -> bool { p.distance_to(&f(a)) <= p
            .distance_to(&b) }
        fn known(b: &B) -> usize { if b.class() != Answer::Known(On) { 1 } else { 2 } }
        fn sized(n: Option<usize>, s: Option<&str>) -> usize { n.unwrap_or(1) }
        const WHY: Assumption = Assumption::registered("planted");
        #[cfg(test)]
        fn in_a_test() -> bool { x().unwrap_or(true) }
    "#;
    let mut sites = Sites::new();
    sites_of("popkern-core/src/planted.rs", text, &mut sites);
    let found: Vec<_> = sites
        .iter()
        .map(|((_, f, k), n)| (f.as_str(), *k, *n))
        .collect();
    assert_eq!(
        found,
        [
            ("class", "class_default", 1),
            ("gap", "number_default", 2),
            ("known", "known_only", 1),
            ("maybe", "bool_default", 1),
            ("maybe", "option_bool", 1),
            ("near", "nearer", 1),
            ("side", "bail", 1),
            ("side", "bool_default", 1),
        ]
    );
    let none = BTreeMap::new();
    assert_eq!(problems(&sites, &none, &BTreeMap::new()).len(), 8);

    // Rows that answer for them; an unreasoned one and an open one over
    // the limit do not.
    let rows = |side: &str| {
        table(&format!(
            "popkern-core/src/planted.rs class class_default 1 data no solid to be in\n\
             popkern-core/src/planted.rs gap number_default 2 harmless best so far\n\
             popkern-core/src/planted.rs known known_only 1 harmless best so far\n\
             popkern-core/src/planted.rs maybe bool_default 1 harmless best so far\n\
             popkern-core/src/planted.rs maybe option_bool 1 harmless best so far\n\
             popkern-core/src/planted.rs near nearer 1 harmless best so far\n\
             popkern-core/src/planted.rs side bail 1 harmless best so far\n\
             popkern-core/src/planted.rs side bool_default 1 {side}\n"
        ))
        .1
    };
    let check = |side| problems(&sites, &none, &rows(side)).len();
    assert_eq!(check("harmless best so far"), 0);
    assert_eq!(check("harmless"), 1);
    assert_eq!(check("open"), 1);
    assert_eq!(check("fillets"), 1);

    let planted = [("a.rs".to_string(), text.to_string())];
    assert_eq!(
        assumptions(&planted),
        BTreeSet::from(["planted".to_string()])
    );
}
