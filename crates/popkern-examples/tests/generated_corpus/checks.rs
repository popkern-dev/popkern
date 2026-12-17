//! The check report each result a scene serves carries (check reports'
//! corpus stage): one JSON object a line, appended to
//! `CORPUS_CHECKS=<file>`, for the corpus's defect census and the paired
//! comparison of two builds.

use popkern_core::topology::BRep;
use popkern_core::validation::report::{CheckOutcome, Defect};

/// Append the check report `result` carries, if `CORPUS_CHECKS` names a
/// file. A served body with no current report is written `"kept":
/// false`: every kernel entry point keeps one, so that is itself a
/// finding. A declined result is written with its error's variant.
pub fn checks_line<E: std::fmt::Debug>(op: impl std::fmt::Debug, result: &Result<BRep, E>) {
    let Ok(path) = std::env::var("CORPUS_CHECKS") else {
        return;
    };
    let row = match result {
        Err(e) => serde_json::json!({
            "op": format!("{op:?}"),
            "served": false,
            "error": variant(&format!("{e:?}")),
        }),
        Ok(body) => match body.check_report() {
            None => serde_json::json!({
                "op": format!("{op:?}"),
                "served": true,
                "kept": false,
                "faces": body.faces.len(),
            }),
            Some(report) => {
                let failed: Vec<String> = report
                    .outcomes()
                    .iter()
                    .filter(|(_, o)| o.failed())
                    .map(|(c, _)| format!("{c:?}"))
                    .collect();
                let skipped: Vec<String> = report
                    .skipped()
                    .map(|(c, why)| format!("{c:?}:{why:?}"))
                    .collect();
                let unmeasured: Vec<String> = report
                    .outcomes()
                    .iter()
                    .filter_map(|(c, o)| match o {
                        CheckOutcome::PassedWhereMeasured { unmeasured }
                        | CheckOutcome::Failed { unmeasured, .. }
                            if !unmeasured.is_empty() =>
                        {
                            Some(format!("{c:?}:{}", unmeasured.len()))
                        }
                        _ => None,
                    })
                    .collect();
                let defects: Vec<String> = report.defects().map(defect_kind).collect();
                serde_json::json!({
                    "op": format!("{op:?}"),
                    "served": true,
                    "kept": true,
                    "faces": body.faces.len(),
                    "profile": format!("{:?}", report.profile()),
                    "clean": report.checked_clean(),
                    "failed": failed,
                    "skipped": skipped,
                    "unmeasured": unmeasured,
                    "defects": defects,
                })
            }
        },
    };
    use std::io::Write;
    let line = format!("{row}\n");
    let written = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)
        .and_then(|mut f| f.write_all(line.as_bytes()));
    if let Err(e) = written {
        panic!("CORPUS_CHECKS {path}: {e}");
    }
}

/// A defect's kind: its variant, `Invalid` or `Quality` qualified.
fn defect_kind(d: &Defect) -> String {
    match (d.as_invalid(), d.as_quality()) {
        (Some(e), _) => format!("Invalid:{}", variant(&format!("{e:?}"))),
        (_, Some(q)) => format!("Quality:{}", variant(&format!("{q:?}"))),
        _ => variant(&format!("{d:?}")),
    }
}

/// The leading variant name of a `Debug` rendering.
fn variant(debug: &str) -> String {
    debug
        .split(|c: char| !(c.is_alphanumeric() || c == '_'))
        .next()
        .unwrap_or_default()
        .to_string()
}
