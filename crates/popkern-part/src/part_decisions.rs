//! Every Part operation keeps the decisions its kernel calls made beside
//! the check report on its body (FD2 S4, design `check-reports.md`
//! §7.3): an operation's whole body runs in [`recorded_part`], and each
//! Part it returns carries the log (`Part::decisions`). A nested
//! operation's decisions pass up into the outer one's log.

use popkern_core::decision::DecisionLog;

use crate::error::PartError;
use crate::part::Part;
use crate::part_partition::{ImprintedPart, SplitPart};

/// A value holding the Parts an operation returns.
pub(crate) trait CarriesParts {
    /// Visit each Part.
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part));
}

impl CarriesParts for Part {
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part)) {
        visit(self);
    }
}

impl<T: CarriesParts> CarriesParts for Vec<T> {
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part)) {
        for item in self {
            item.for_each_part(visit);
        }
    }
}

impl<T: CarriesParts, X> CarriesParts for (T, X) {
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part)) {
        self.0.for_each_part(visit);
    }
}

impl CarriesParts for SplitPart {
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part)) {
        visit(&mut self.part);
    }
}

impl CarriesParts for ImprintedPart {
    fn for_each_part(&mut self, visit: &mut dyn FnMut(&mut Part)) {
        visit(&mut self.part);
    }
}

/// Run a Part operation recording its decisions, and give each Part it
/// returns the log.
pub(crate) fn recorded_part<T: CarriesParts>(
    operation: impl FnOnce() -> Result<T, PartError>,
) -> Result<T, PartError> {
    let (result, log): (Result<T, PartError>, DecisionLog) =
        popkern_core::decision::record(operation);
    result.map(|mut parts| {
        parts.for_each_part(&mut |part| part.set_decisions(log.clone()));
        parts
    })
}

impl Part {
    /// What the operation that produced this part decided.
    pub fn decisions(&self) -> &popkern_core::decision::DecisionLog {
        &self.decisions
    }

    pub(crate) fn set_decisions(&mut self, log: popkern_core::decision::DecisionLog) {
        self.decisions = log;
    }

    /// What was checked on this part's body: the serving profile's
    /// report, kept on the body when the part was made (`None` only if
    /// the body was changed since, which a Part never does).
    pub fn check_report(&self) -> Option<&popkern_core::validation::CheckReport> {
        self.brep().check_report()
    }

    /// Check this part's body with every validation check (the full
    /// profile), without changing the part.
    pub fn check_full(&self) -> popkern_core::validation::CheckReport {
        self.brep()
            .check_profile(popkern_core::validation::CheckProfile::Full)
    }
}

#[cfg(test)]
#[path = "part_decisions_tests.rs"]
mod tests;
