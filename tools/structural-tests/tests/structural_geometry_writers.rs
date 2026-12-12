//! Structural test: a fin's pcurve or origin, an edge's curve and a
//! vertex's position are written only through the edit journal's
//! setters and stamped accessors (PK-1394), so an operation reads what it
//! changed instead of guessing.
//!
//! A RATCHET over every non-test source file outside
//! `crates/popkern-core/src/topology/edit_journal*`. A line counts when it
//! writes one of those fields (`=`, a compound assignment, `.take()`,
//! `.replace(`, `.as_mut()`, `.get_or_insert`, `.insert(`, a component
//! assignment `.x =`, or `&mut` of the field):
//!
//! - straight into an arena (`.vertices[..].position`, `.edges[..].curve`,
//!   `.half_edges[..].pcurve` / `.origin`, or a raw `get_mut(..)` chain on
//!   the line), or
//! - through a binding whose definition, within the 80 lines above, takes
//!   raw mutable access to that arena (`.edges.get_mut(`, `values_mut()`,
//!   `iter_mut()`, `&mut x.edges[..]`).
//!
//! `face_use_pcurves` is written only by its storage module. Bindings
//! from `vertex_mut`, `edge_mut` and `fin_mut` are stamped and do not
//! count. Test items (`#[cfg(test)]` modules and functions) are not counted. A file fails when its count rises above its entry
//! in `geometry_writers_baseline.txt` or it is absent and has any; the
//! task exits with the baseline empty. The shadow check
//! (`edit_journal_shadow.rs`) catches at run time what this scan cannot
//! see.

use std::collections::BTreeMap;
use std::path::Path;

fn workspace_root() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

/// The journal's home: the only raw writer.
const JOURNAL: &[&str] = &[
    "crates/popkern-core/src/topology/edit_journal",
    "crates/popkern-core/src/topology/brep_face_use_trim_storage.rs",
];

/// Files whose matches are not body entities, each with its reason.
const NOT_ENTITY: &[(&str, &str)] = &[
    (
        "crates/popkern-mesh/src/vertex_snap.rs",
        "face meshes' own vertices",
    ),
    (
        "crates/popkern-bool/src/merge/graph_split.rs",
        "the intersection graph's own half-edges",
    ),
    (
        "crates/popkern-bool/src/merge/graph_split_node.rs",
        "the intersection graph's own half-edges",
    ),
    (
        "crates/popkern-bool/src/merge/graph_split_pcurve.rs",
        "the intersection graph's own half-edges",
    ),
    (
        "crates/popkern-bool/src/merge/graph_duplicates.rs",
        "the intersection graph's own half-edges",
    ),
];

/// (arena, fields of its entity a write may touch).
const ARENAS: &[(&str, &[&str])] = &[
    ("vertices", &["position"]),
    ("edges", &["curve"]),
    ("half_edges", &["pcurve", "origin"]),
    ("faces", &["surface"]),
];

const ALL_FIELDS: &[&str] = &["position", "curve", "pcurve", "origin", "surface"];

fn is_ident(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// Whether the text after a field name mutates it.
fn mutates(after: &str) -> bool {
    let t = after.trim_start();
    if let Some(rest) = t.strip_prefix('=') {
        return !rest.starts_with('=');
    }
    [
        "+=",
        "-=",
        "*=",
        ".take()",
        ".replace(",
        ".as_mut()",
        ".get_or_insert",
        ".insert(",
        ".as_deref_mut()",
    ]
    .iter()
    .any(|p| t.starts_with(p))
        || [".x", ".y", ".z"].iter().any(|c| {
            t.strip_prefix(c).is_some_and(|r| {
                let r = r.trim_start();
                (r.starts_with('=') && !r.starts_with("=="))
                    || ["+=", "-=", "*="].iter().any(|o| r.starts_with(o))
            })
        })
}

/// Each `(receiver binding or "", field)` written on `line`: the binding
/// is the identifier right before `.field` ("" when it follows `]` or `)`).
fn writes(line: &str) -> Vec<(String, &'static str, usize)> {
    let mut out = Vec::new();
    for &field in ALL_FIELDS {
        let pat = format!(".{field}");
        for (i, _) in line.match_indices(&pat) {
            let end = i + pat.len();
            if line[end..].chars().next().is_some_and(is_ident) {
                continue;
            }
            let before = &line[..i];
            let mut_ref = before.trim_end().ends_with("&mut")
                || before
                    .rsplit_once("&mut ")
                    .is_some_and(|(_, expr)| !expr.contains([' ', ',', '(']))
                || (before.contains("ref mut ")
                    && before.trim_end().ends_with(|c: char| is_ident(c))
                    && before.contains('='));
            if !mutates(&line[end..]) && !mut_ref {
                continue;
            }
            let binding: String = before
                .chars()
                .rev()
                .take_while(|&c| is_ident(c))
                .collect::<Vec<_>>()
                .into_iter()
                .rev()
                .collect();
            out.push((binding, field, i));
        }
    }
    out
}

/// Whether `text` takes raw mutable access to an arena holding `field`.
fn raw_access(text: &str, field: &str) -> bool {
    ARENAS
        .iter()
        .filter(|(_, fields)| fields.contains(&field))
        .any(|(arena, _)| {
            [
                format!(".{arena}.get_mut("),
                format!(".{arena}.values_mut()"),
                format!(".{arena}.iter_mut()"),
            ]
            .iter()
            .any(|p| text.contains(p.as_str()))
                || text.match_indices("&mut ").any(|(i, _)| {
                    let rest = &text[i + 5..];
                    let expr: String = rest
                        .chars()
                        .take_while(|&c| is_ident(c) || c == '.' || c == '[' || c == ']')
                        .collect();
                    expr.contains(&format!(".{arena}[")) || expr.ends_with(&format!(".{arena}"))
                })
        })
}

/// Whether the write at `at` on `line` goes straight into an arena.
fn into_arena(line: &str, field: &str, at: usize) -> bool {
    let before = &line[..at];
    ARENAS
        .iter()
        .filter(|(_, fields)| fields.contains(&field))
        .any(|(arena, _)| {
            let indexed = before.trim_end().ends_with(']')
                && before
                    .rfind(&format!(".{arena}["))
                    .is_some_and(|k| !before[k..].contains(' '));
            indexed || raw_access(before, field)
        })
}

/// Write occurrences in `text`'s production part.
fn count(text: &str) -> usize {
    let production = popkern_lints::production_text(text);
    let lines: Vec<&str> = production.lines().collect();
    let mut n = 0;
    for (k, line) in lines.iter().enumerate() {
        if line.trim_start().starts_with("//") {
            continue;
        }
        for op in [
            "insert(", "remove(", "retain(", "clear(", "entry(", "get_mut(",
        ] {
            n += line.matches(&format!("face_use_pcurves.{op}")).count();
        }
        // A statement continued from the lines above (`brep.vertices` /
        // `.get_mut(v)` / `.ok_or(..)?` / `.position = p`) is read whole.
        let mut start = k;
        while start > 0 && lines[start].trim_start().starts_with('.') && k - start < 8 {
            start -= 1;
        }
        let head: String = lines[start..k].iter().map(|l| l.trim()).collect();
        for (binding, field, at) in writes(line) {
            let joined = format!("{head}{}", line[..at].trim_start());
            if into_arena(&joined, field, joined.len()) || into_arena(line, field, at) {
                n += 1;
                continue;
            }
            if binding.is_empty() {
                continue;
            }
            let defined = (k.saturating_sub(80)..=k).rev().find(|&j| {
                let l = if j == k { &line[..at] } else { lines[j] };
                l.match_indices(binding.as_str()).any(|(i, _)| {
                    let pre = l[..i].trim_end();
                    let ok_end = !l[i + binding.len()..].chars().next().is_some_and(is_ident);
                    let ok_start = !l[..i].chars().last().is_some_and(is_ident);
                    let in_pattern = (pre.ends_with('(') || pre.ends_with(','))
                        && (l.contains("for ") || l.contains("let "));
                    ok_start
                        && ok_end
                        && (pre.ends_with("let")
                            || pre.ends_with("let mut")
                            || pre.ends_with("Some(")
                            || pre.ends_with("for")
                            || pre.ends_with("for mut")
                            || pre.ends_with('|')
                            || pre.ends_with("mut")
                            || in_pattern)
                })
            });
            if let Some(j) = defined {
                let upto = if j == k { k } else { (j + 4).min(k) };
                let mut def: String = lines[j..upto].iter().map(|l| l.trim()).collect();
                if j == k || upto == k {
                    def.push_str(&line[..at]);
                }
                if raw_access(&def, field) {
                    n += 1;
                }
            }
        }
    }
    n
}

fn baseline() -> BTreeMap<String, usize> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("geometry_writers_baseline.txt");
    let text = std::fs::read_to_string(&path).unwrap_or_default();
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let (file, n) = l.rsplit_once(' ').expect("`path count`");
            (file.to_string(), n.parse().expect("count"))
        })
        .collect()
}

fn counts() -> BTreeMap<String, usize> {
    let root = workspace_root();
    let mut out = BTreeMap::new();
    for file in popkern_lints::find_rs_files(&root.join("crates")) {
        let rel = file
            .strip_prefix(&root)
            .expect("under root")
            .to_string_lossy()
            .replace('\\', "/");
        let test_file = rel.contains("/tests/")
            || rel.contains("/integration_tests")
            || rel.contains("/tests_")
            || rel.ends_with("_test_helpers.rs")
            || rel.ends_with("_tests.rs")
            || rel.ends_with("/tests.rs");
        if test_file
            || JOURNAL.iter().any(|s| rel.starts_with(s))
            || NOT_ENTITY.iter().any(|(f, _)| rel == *f)
        {
            continue;
        }
        let n = count(&std::fs::read_to_string(&file).unwrap_or_default());
        if n > 0 {
            out.insert(rel, n);
        }
    }
    out
}

#[test]
fn entity_geometry_is_written_only_through_the_journal() {
    let base = baseline();
    let now = counts();
    let mut problems = Vec::new();
    for (file, n) in &now {
        match base.get(file) {
            Some(b) if n <= b => {}
            Some(b) => problems.push(format!(
                "{file}: {n} raw geometry writes, baseline {b}: use the journal's setters"
            )),
            None => problems.push(format!(
                "{file}: {n} raw geometry writes, none allowed: use set_vertex_position, \
                 set_edge_curve, set_fin_pcurve, set_fin_origin or vertex_mut/edge_mut/fin_mut"
            )),
        }
    }
    for (file, b) in &base {
        let n = now.get(file).copied().unwrap_or(0);
        if n < *b {
            problems.push(format!(
                "{file}: down to {n} from {b}: lower its baseline entry (delete it at 0)"
            ));
        }
    }
    assert!(
        problems.is_empty(),
        "{} geometry-writer ratchet problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

#[test]
fn the_ratchet_sees_raw_writes_and_not_stamped_ones() {
    // Its own failing state: each raw form counts once; the setters, the
    // stamped accessors, reads, comparisons and test modules do not.
    let raw = "\
fn f(b: &mut BRep) {
    b.vertices[v].position = p;
    b.edges[e].curve.take();
    if let Some(h) = b.half_edges.get_mut(h) {
        h.pcurve = None;
    }
    let v = &mut b.vertices[w];
    v.position.x += 1.0;
    b.face_use_pcurves.remove(&k);
    for fin in b.half_edges.values_mut() {
        fin.origin = keep;
    }
    b.vertices
        .get_mut(v)
        .ok_or(\"stale\")?
        .position = p;
    for (_, e) in &mut b.edges {
        if let Some(ref mut c) = e.curve {
            c.t_start = 0.0;
        }
    }
}
";
    assert_eq!(count(raw), 8);
    let clean = "\
fn f(b: &mut BRep) {
    b.set_vertex_position(v, p);
    if let Some(e) = b.edge_mut(e) {
        e.curve = None;
    }
    let same = b.vertices[v].position == p;
    let q = b.vertices[v].position;
    // b.vertices[v].position = p;
}
#[cfg(test)]
mod tests {
    fn g(b: &mut BRep) { b.vertices[v].position = p; }
}
";
    assert_eq!(count(clean), 0);
}
