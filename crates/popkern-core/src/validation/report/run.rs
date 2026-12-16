//! Running a profile: each check in the profile's order, its outcome
//! recorded, the skips named.

use super::table::{ALL_CHECKS, RunCache, collects_all, profile_checks, run_check};
use super::{BodyCheck, CheckOutcome, CheckProfile, CheckReport, CheckRequest, SkipReason};
use crate::topology::BRep;

impl BRep {
    /// Check the body as `request` asks and report every check: what
    /// ran and what it found, what was skipped and why.
    pub fn check(&self, request: &CheckRequest) -> CheckReport {
        let profile = request.profile;
        let collect = collects_all(profile);
        let checks = profile_checks(profile);
        let mut cache = RunCache::default();
        let mut outcomes: Vec<(BodyCheck, CheckOutcome)> = Vec::with_capacity(ALL_CHECKS.len());
        let mut first_failure: Option<BodyCheck> = None;
        for &check in checks {
            let requested = super::healing_checks::requested(check, request);
            let outcome = match skip_reason(check, profile, first_failure, &outcomes)
                .or((!requested).then_some(SkipReason::NotInProfile))
            {
                Some(reason) => CheckOutcome::Skipped(reason),
                None => {
                    let run = run_check(self, check, collect, request, &mut cache);
                    if run.defects.is_empty() {
                        if run.unmeasured.is_empty() {
                            CheckOutcome::Passed
                        } else {
                            CheckOutcome::PassedWhereMeasured {
                                unmeasured: run.unmeasured,
                            }
                        }
                    } else {
                        first_failure.get_or_insert(check);
                        CheckOutcome::Failed {
                            defects: run.defects,
                            findings: run.findings,
                            unmeasured: run.unmeasured,
                        }
                    }
                }
            };
            outcomes.push((check, outcome));
        }
        for check in ALL_CHECKS {
            if !checks.contains(&check) {
                outcomes.push((check, CheckOutcome::Skipped(SkipReason::NotInProfile)));
            }
        }
        CheckReport { profile, outcomes }
    }

    /// [`BRep::check`] with a profile that needs no parameters.
    pub fn check_profile(&self, profile: CheckProfile) -> CheckReport {
        self.check(&CheckRequest::new(profile))
    }
}

/// Why `check` does not run now, if it does not.
///
/// A profile that stops at the first failure stops there. In the full
/// profile, the self-intersection check needs every earlier check to
/// have passed (a broken body gives false crossings), and the region
/// sense check needs the body not to cross itself (it then has no
/// inside); a self-intersection check skipped for its own precondition
/// found no crossing, so region sense runs, as it always has.
pub(super) fn skip_reason(
    check: BodyCheck,
    profile: CheckProfile,
    first_failure: Option<BodyCheck>,
    done: &[(BodyCheck, CheckOutcome)],
) -> Option<SkipReason> {
    if let Some(failed) = first_failure
        && !collects_all(profile)
    {
        return Some(SkipReason::StoppedAtFailure { failed });
    }
    match check {
        BodyCheck::SelfIntersection => {
            first_failure.map(|needs| SkipReason::PreconditionFailed { needs })
        }
        BodyCheck::RegionSense => done
            .iter()
            .any(|(c, o)| *c == BodyCheck::SelfIntersection && o.failed())
            .then_some(SkipReason::PreconditionFailed {
                needs: BodyCheck::SelfIntersection,
            }),
        _ => None,
    }
}
