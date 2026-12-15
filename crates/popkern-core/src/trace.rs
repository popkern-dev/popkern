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
pub fn shadow_line(line: &str) {
    let Some(path) = std::env::var_os("POPKERN_COMPLEX_SHADOW_LOG") else {
        return;
    };
    use std::io::Write;
    if let Ok(mut f) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = writeln!(f, "{}\t{line}", log_label());
    }
}

/// Record an undecided outcome (foundations plan W6.2): `name` is its
/// entry in the `Undecided` register
/// (`tools/structural-tests/undecided_register.txt`), and a structural
/// test ties every undecided variant in the workspace to an entry whose
/// name a non-test source passes here. Written as an `Undecided <name>
/// <detail>` shadow line, which the corpus counts per cell.
pub fn undecided(name: &'static str, detail: &str) {
    if trace_enabled("undecided") {
        eprintln!("[undecided] {name} {detail}");
    }
    shadow_line(&format!("Undecided {name} {detail}"));
}
