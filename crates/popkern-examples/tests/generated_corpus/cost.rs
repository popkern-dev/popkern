//! Where a scene's time goes: `CORPUS_COST=<file>` writes one line as
//! each step begins and one as it ends, so a scene stopped by a time
//! limit still names the step it was in. Booleans are kept apart from the
//! judge's own work (validation, volumes, meshes).

use std::io::Write;
use std::sync::OnceLock;
use std::time::Instant;

use popkern_core::error::ValidationError;
use popkern_core::topology::BRep;

fn sink() -> Option<&'static (std::path::PathBuf, Instant)> {
    static SINK: OnceLock<Option<(std::path::PathBuf, Instant)>> = OnceLock::new();
    SINK.get_or_init(|| std::env::var_os("CORPUS_COST").map(|p| (p.into(), Instant::now())))
        .as_ref()
}

fn line(text: &str) {
    if let Some((path, _)) = sink()
        && let Ok(mut f) = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
    {
        let _ = writeln!(f, "{text}");
    }
}

/// Run `work` as the step `name`, its begin and end written to the cost
/// file: `begin <ms since start> <name>`, `end <ms taken> <name>`.
pub fn step<T>(name: &str, work: impl FnOnce() -> T) -> T {
    let Some((_, start)) = sink() else {
        return work();
    };
    line(&format!("begin {} {name}", start.elapsed().as_millis()));
    let began = Instant::now();
    let out = work();
    line(&format!("end {} {name}", began.elapsed().as_millis()));
    out
}

/// `validate_all`, as a step of the judge.
pub fn validate_all(body: &BRep) -> Vec<ValidationError> {
    step("judge validate", || body.validate_all())
}
