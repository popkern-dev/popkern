//! Topic-based diagnostic tracing.
//!
//! One env var replaces the historical per-subsystem trace flags:
//! `POPKERN_TRACE=topic1,topic2` enables the named topics,
//! `POPKERN_TRACE=all` enables everything. Topic names are the
//! semantic subsystem names (`boolean`, `sphere-fit`, `fragment-walk`,
//! …) — see `docs/reference/debug-flags.md` for the registry.
//!
//! The topic set is parsed once per process (`OnceLock`): reads are a
//! lock-free set lookup, so hot loops can gate on `trace_enabled`
//! without taking the process env lock per item (which measurably
//! serialized parallel pipeline stages when traces were raw env
//! reads). Tests that need a topic must set the env var before the
//! process's first `trace_enabled` call.

use std::collections::BTreeSet;
use std::sync::OnceLock;

fn topics() -> &'static Option<BTreeSet<String>> {
    static TOPICS: OnceLock<Option<BTreeSet<String>>> = OnceLock::new();
    TOPICS.get_or_init(|| {
        let raw = std::env::var("POPKERN_TRACE").ok()?;
        Some(
            raw.split(',')
                .map(|t| t.trim().to_ascii_lowercase())
                .filter(|t| !t.is_empty())
                .collect(),
        )
    })
}

/// Whether diagnostic tracing is enabled for `topic`.
///
/// `POPKERN_TRACE=all` enables every topic. Topic matching is exact
/// (after ASCII-lowercasing the env list); topics are kebab-case
/// subsystem names.
pub fn trace_enabled(topic: &str) -> bool {
    match topics() {
        Some(set) => set.contains("all") || set.contains(topic),
        None => false,
    }
}

/// The label a shadow line carries: the test thread's name, or, on a
/// thread the test spawned (a bigger stack, a worker pool), the test
/// the process was started for: nextest runs each test in its own
/// process, naming it as the first non-flag argument.
fn log_label() -> String {
    if let Some(name) = std::thread::current().name()
        && name != "main"
    {
        return name.to_string();
    }
    std::env::args()
        .skip(1)
        .find(|a| !a.starts_with('-'))
        .unwrap_or_else(|| "?".to_string())
}

/// Whether a shadow file is named (`POPKERN_COMPLEX_SHADOW_LOG`), so a
/// decision site renders its line only when someone will read it.
pub fn shadow_log_enabled() -> bool {
    std::env::var_os("POPKERN_COMPLEX_SHADOW_LOG").is_some()
}

/// Append `line` to `POPKERN_COMPLEX_SHADOW_LOG`, when set, labelled
/// with the test it ran under, so a whole test-suite or corpus run (one
/// process per test or scene) is measured at once. Observability only:
/// nothing reads the file back.
pub(crate) fn shadow_line(line: &str) {
    let Some(path) = std::env::var_os("POPKERN_COMPLEX_SHADOW_LOG") else {
        return;
    };
    append_line(std::path::Path::new(&path), &log_label(), line);
}

/// Append `label`, a tab, `line` and a newline to `path` in one write:
/// parallel workers emit at once, and a line written in pieces (the
/// label, then the text) interleaved with another worker's.
fn append_line(path: &std::path::Path, label: &str, line: &str) {
    use std::io::Write;
    let whole = format!("{label}\t{line}\n");
    if let Ok(mut f) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = f.write_all(whole.as_bytes());
    }
}

#[cfg(test)]
mod tests {
    /// Eight threads appending at once leave only whole lines: the
    /// shadow file is read line by line, per scene.
    #[test]
    fn concurrent_appends_keep_whole_lines() {
        let dir = std::env::temp_dir().join(format!("popkern-shadow-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("dir");
        let path = dir.join("shadow.log");
        let _ = std::fs::remove_file(&path);
        let text = "x".repeat(300);
        std::thread::scope(|s| {
            for t in 0..8 {
                let (path, text) = (&path, &text);
                s.spawn(move || {
                    for i in 0..500 {
                        super::append_line(path, &format!("t{t}"), &format!("{i} {text}"));
                    }
                });
            }
        });
        let read = std::fs::read_to_string(&path).expect("read");
        let _ = std::fs::remove_dir_all(&dir);
        let lines: Vec<&str> = read.lines().collect();
        assert_eq!(lines.len(), 8 * 500);
        for l in lines {
            let (label, rest) = l.split_once('\t').expect("a label");
            assert!(label.starts_with('t') && label.len() == 2, "{l:.80}");
            assert!(rest.ends_with(&text) && !rest.contains('\t'), "{l:.80}");
        }
    }
}
