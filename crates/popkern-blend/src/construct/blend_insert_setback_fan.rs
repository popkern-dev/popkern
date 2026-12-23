//! The KP20 cap of a corner's setback caps, and when a fit beats it.

use popkern_core::attempt::{AttemptsExhausted, Budget};
use popkern_core::topology::BRep;

use super::{InsertVertexBlendOutput, RungStep, SetbackRung, commit};
use crate::construct::setback_cap_fairness::{CAP_FAIRNESS_BOUND, CapInterior, cap_interior};
use crate::construct::setback_decline::SetbackCapStrategy;
use crate::construct::setback_vertex_topology::{
    SetbackTopologyOutcome, setback_fan_commit::fan_seam_g2_failure,
};
use crate::types::{
    ApexConstructionDiagnostic, ContinuityLevel, CornerMethod, SetbackCapFairness,
    SetbackFitAttempt, SetbackFitDiagnostic, SetbackFitMode, SetbackFitOutcome,
};

/// A KP20 fan a fairer cap may beat: past the fairness bound, or under a
/// G2 request below G2.
pub(super) struct RivalFan {
    /// The model it is built in, where it may still serve: not when it
    /// nearly folds.
    pub model: Option<BRep>,
    pub outcome: SetbackTopologyOutcome,
    pub achieved: ContinuityLevel,
    pub interior: CapInterior,
}

impl SetbackRung<'_> {
    /// The KP20 cap. It serves both continuity levels: it is the proven
    /// watertight tiling and a G2 cap satisfies G1.
    ///
    /// Under a G2 request a fan whose seams read below G2
    /// ([`fan_seam_g2_failure`]: its dense seam sampling or the
    /// certified blend evidence, PK-596) hands the corner to the
    /// curvature-weighted fit first (`try_fit`, unless it already ran):
    /// the pyramid-4 h 0.25 r 0.05 apex fan certifies g2 2.9e-1 where
    /// the fit certifies G2 at 2.8e-2. When the fit declines, the fan
    /// serves as a measured G1 downgrade — it still beats every other
    /// fallback measured on that class (rim+verticals box: the fan's
    /// seams at g1 2.9e-3 / g2 5.4e-2 against the Gregory fallback's
    /// 27° crease; pyramid-4 h 3 r 0.05: fan g2 8.8e-2 against the
    /// tangent fit's 19) — recorded G1 on every piece, which the corner
    /// downgrade warning names. The fan is kept, not rebuilt: it does
    /// not depend on the request.
    ///
    /// A fan whose interior bends past [`CAP_FAIRNESS_BOUND`] (PK-612,
    /// see `setback_cap_fairness`) tries every fit the request admits,
    /// and the fit serves when its own interior is fairer. Otherwise
    /// the fan serves, with both readings on the record.
    pub(super) fn kp20(
        &self,
        brep: &mut BRep,
        record: &mut SetbackFitDiagnostic,
    ) -> Result<RivalFan, String> {
        let outcome = self
            .surgery(brep, SetbackCapStrategy::Kp20)
            .map_err(|d| d.reason)?;
        // A KP20 (G2-interior) cap on G1 sweeps yields a G1 blend.
        let g2_failure = (self.requested_continuity == ContinuityLevel::G2)
            .then(|| fan_seam_g2_failure(brep, &outcome.cap_faces))
            .flatten();
        let achieved = if self.requested_continuity == ContinuityLevel::G2 && g2_failure.is_none() {
            ContinuityLevel::G2
        } else {
            ContinuityLevel::G1
        };
        let interior = if crate::dispatch_overrides::cap_fairness_ladder_disabled() {
            CapInterior {
                overshoot: 0.0,
                regularity: f64::INFINITY,
            }
        } else {
            cap_interior(brep, &outcome.cap_faces, self.r_min)
        };
        let mut fan = RivalFan {
            model: None,
            outcome,
            achieved,
            interior,
        };
        if !interior.unfair() && g2_failure.is_none() {
            return Ok(fan);
        }
        let mut reasons = Vec::new();
        if let Some(reason) = &g2_failure {
            reasons.push(format!("G2 not reached, G1 downgrade held: {reason}"));
        }
        if interior.near_fold() {
            reasons.push(format!(
                "fan nearly folds (interior regularity {:.3e} under {:.0e})",
                interior.regularity,
                crate::construct::setback_cap_fairness::CAP_MIN_REGULARITY
            ));
        }
        if interior.unfair() {
            reasons.push(format!(
                "fan interior curvature {:.2} / r_min over the fairness bound \
                 {CAP_FAIRNESS_BOUND}",
                interior.overshoot
            ));
            record.fairness = Some(SetbackCapFairness {
                kp20: interior.overshoot,
                fit: None,
                bound: CAP_FAIRNESS_BOUND,
            });
        }
        record.kp20_decline = reasons.join("; ");
        // Out of the corner's way while others run.
        let model = std::mem::replace(brep, self.commit_snapshot.clone());
        fan.model = (!interior.near_fold()).then_some(model);
        Ok(fan)
    }

    /// The fit that beats `fan`, if one does. An unfair fan tries every
    /// fit the request admits; a fair fan below G2 tries the
    /// curvature-weighted fits for a G2 cap.
    pub(super) fn fairer_fit(
        &self,
        brep: &mut BRep,
        record: &mut SetbackFitDiagnostic,
        fan: &RivalFan,
        budget: &mut Budget,
    ) -> Result<Option<InsertVertexBlendOutput>, AttemptsExhausted> {
        let (unfair, near_fold) = (fan.interior.unfair(), fan.interior.near_fold());
        let overshoot = fan.interior.overshoot;
        let ladder = self.fits_left(record, |mode| {
            unfair || mode == SetbackFitMode::CurvatureWeighted
        });
        if ladder.is_empty() {
            return Ok(None);
        }
        let step = self.fit(
            brep,
            record,
            &ladder,
            unfair.then_some(overshoot),
            // A fit serves over an unfair fan only when fairer, unless
            // the fan nearly folds.
            (unfair && !near_fold).then_some(overshoot),
            budget,
        )?;
        let RungStep::Served((infos, boundary, mut diagnostics)) = step else {
            return Ok(None);
        };
        if !unfair {
            return Ok(Some((infos, boundary, diagnostics)));
        }
        let fit = served_attempt(record)
            .and_then(|a| a.interior)
            .unwrap_or(f64::INFINITY);
        if let Some(fairness) = record.fairness.as_mut() {
            fairness.fit = Some(fit);
        }
        if near_fold || fit < overshoot {
            for diagnostic in &mut diagnostics {
                if let ApexConstructionDiagnostic::SetbackFit(served) = diagnostic {
                    served.fairness = record.fairness;
                }
            }
            return Ok(Some((infos, boundary, diagnostics)));
        }
        // The fit is no fairer: the fan serves.
        *brep = self.commit_snapshot.clone();
        record.served = None;
        if let Some(last) = served_attempt(record)
            && let SetbackFitOutcome::Served(certified) = last.outcome
        {
            last.outcome = SetbackFitOutcome::Rejected {
                certified,
                reason: format!(
                    "interior curvature {fit:.2} / r_min, no fairer than the fan's \
                     {overshoot:.2}"
                ),
            };
        }
        Ok(None)
    }

    /// The fan's corner records, once the body validates.
    pub(super) fn serve_fan(
        &self,
        brep: &mut BRep,
        fan: &RivalFan,
    ) -> Result<InsertVertexBlendOutput, String> {
        commit(brep, &self.commit_snapshot, &fan.outcome, |f, _| {
            self.info(f, CornerMethod::Gregory, fan.achieved, None)
        })
    }
}

/// The record's served fit attempt (at most one serves).
fn served_attempt(record: &mut SetbackFitDiagnostic) -> Option<&mut SetbackFitAttempt> {
    record
        .attempts
        .iter_mut()
        .find(|a| matches!(a.outcome, SetbackFitOutcome::Served(_)))
}
