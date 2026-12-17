//! What was checked on the bodies a feature served (FD2 S4, design
//! `check-reports.md` §7.4): each body the feature touched, read at the
//! feature's boundary inside its decision scope. The kernel's report is
//! taken when it is current and covers the serving profile (the entry
//! point kept it, and nothing the feature did after its kernel call
//! changed the body); otherwise the body is checked here.

use popkern_core::topology::BRep;
use popkern_core::validation::{CheckProfile, CheckReport};

use crate::node::BodyId;
use crate::working_bodies::WorkingBodies;

/// The serving report of `body`: kept and current, or checked now.
fn serving_report(body: &BRep) -> CheckReport {
    match body.check_report() {
        Some(report) if report.covers(CheckProfile::Serving) => report.clone(),
        _ => body.check_profile(CheckProfile::Serving),
    }
}

/// The reports of `touched`'s bodies, in body order.
pub(crate) fn feature_checks(
    bodies: &WorkingBodies,
    touched: impl IntoIterator<Item = BodyId>,
) -> Vec<(BodyId, CheckReport)> {
    let mut ids: Vec<BodyId> = touched.into_iter().collect();
    ids.sort();
    ids.dedup();
    ids.into_iter()
        .filter_map(|id| bodies.get(&id).map(|b| (id, serving_report(b))))
        .collect()
}

#[cfg(test)]
#[path = "feature_checks_tests.rs"]
mod tests;
