//! The stamp census line of a served body (tolerant-modeling-foundations
//! T0).

/// `CORPUS_CENSUS=1` (=2 with the measure's audit) writes one served
/// body's stamp census as a `census` line (tolerant-modeling-foundations
/// T0): structured JSON for the census tally, not a trace.
pub fn census_line(op: impl std::fmt::Debug, body: &popkern_core::topology::BRep) {
    let audit = match std::env::var("CORPUS_CENSUS").as_deref() {
        Ok("1") => false,
        Ok("2") => true,
        _ => return,
    };
    let c = if audit {
        body.tolerance_census_audited()
    } else {
        body.tolerance_census()
    };
    eprintln!(
        "census {op:?} {}",
        serde_json::to_string(&c).unwrap_or_default()
    );
}
