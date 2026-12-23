//! The setback caps of a corner (PK-094 surgery entry, PK-225 N=3
//! production gate, PK-574 fitted caps): the climb of `CapRung`. See
//! `corner_ladders` for the orders and
//! `docs/architecture/variational-corner-fit.md` for the fits.

use super::InsertVertexBlendOutput;
use super::blend_insert_diagnostics::setback_decline_diagnostic;
use popkern_core::attempt::{AttemptsExhausted, Budget, Climb, Rung};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, VertexHandle};

use crate::construct::corner_ladders::{CapRung, CornerOrders};
use crate::construct::setback_decline::{SetbackCapStrategy, SetbackDecline};
use crate::construct::setback_vertex_topology::{
    SetbackTopologyOutcome, try_setback_boundary_surgery,
};
use crate::fillet_surface::FilletSurfaceResult;
use crate::types::{
    ApexConstructionDiagnostic, ContinuityLevel, CornerConstruction, CornerMethod, CornerPatchInfo,
    CornerSubPatchProvenance, SetbackFitDiagnostic,
};
use crate::vertex_classifier::VertexBlendClassification;

#[path = "blend_insert_setback_fit_step.rs"]
mod fit_step;
use crate::construct::blend_insert_setback_user as user;

#[path = "blend_insert_setback_ball.rs"]
mod ball;
#[path = "blend_insert_setback_fan.rs"]
mod fan;
use fan::RivalFan;

/// What the setback caps came to.
pub(super) enum CapsOutcome {
    /// A cap serves.
    Served(InsertVertexBlendOutput),
    /// No cap serves and nothing else may stand in: the apply phase
    /// turns the diagnostics into a failure instead of a fallback.
    Refused(Vec<ApexConstructionDiagnostic>),
    /// No cap serves; `diagnostics` carry the fits' record whenever they
    /// ran.
    Declined {
        reason: String,
        diagnostics: Vec<ApexConstructionDiagnostic>,
    },
    /// The caps do not reach this corner.
    NotReached,
}

/// One rung's verdict: served, declined at the shared carve (no
/// construction on this carve can serve), or declined with a reason the
/// next one may overcome.
enum RungStep {
    Served(InsertVertexBlendOutput),
    CarveDeclined(String),
    Declined(String),
}

/// The per-corner inputs every ladder step shares.
struct SetbackRung<'a> {
    vertex: VertexHandle,
    n_sides: usize,
    fillet_surfaces_pre: &'a [FilletSurfaceResult],
    tolerance: &'a Tolerance,
    requested_continuity: ContinuityLevel,
    classification: VertexBlendClassification,
    cap_presolve: Option<&'a crate::construct::setback_cap_presolve::SetbackCapPresolveEntry>,
    commit_snapshot: BRep,
    /// The corner's smallest fillet radius, the fairness measure's unit.
    r_min: f64,
    /// User-set stations by fillet index (PK-623); empty: automatic.
    stations: &'a [Option<f64>],
    /// The rungs the request gives the corner.
    orders: &'a CornerOrders,
}

/// Climb the setback caps of `orders`, each construction transactional
/// on the same carve.
///
/// A corner with a user setback (`user`, PK-623) is served at its
/// stations or refused: only the variational fits on the bridged and
/// bowed borders honour stations, so the KP20 fan and the corners border
/// are not tried. A station outside the corner's admissible range is
/// refused before any construction.
///
/// # Errors
/// When a served cap leaves an invalid body, the corner then having no
/// smooth blend at all, or when `budget` is spent.
#[allow(clippy::too_many_arguments)]
pub(super) fn setback_caps(
    brep: &mut BRep,
    vertex: VertexHandle,
    edge_indices: &[usize],
    fillet_surfaces_pre: &[FilletSurfaceResult],
    tolerance: &Tolerance,
    requested_continuity: ContinuityLevel,
    classification: VertexBlendClassification,
    setback_min_n: usize,
    cap_presolve: Option<&crate::construct::setback_cap_presolve::SetbackCapPresolveEntry>,
    corner: &user::CornerRequest,
    orders: &CornerOrders,
    r_min: f64,
    budget: &mut Budget,
) -> Result<CapsOutcome, String> {
    let (corner_cap, user) = (corner.cap, corner.user.as_ref());
    // A user setback asks for the setback construction itself, so it
    // claims any corner of three or more rounds, the sphere-owned
    // orthogonal corner included.
    let setback_min_n = if user.is_some() { 3 } else { setback_min_n };
    let reachable = corner_cap.construction != CornerConstruction::Classic
        && crate::construct::setback_vertex_topology::setback_topology_commit_enabled()
        && edge_indices.len() >= setback_min_n;
    if !reachable {
        return Ok(match user {
            Some(user) if user.named => CapsOutcome::Refused(vec![user::unavailable(
                vertex,
                "the setback construction does not reach this corner".to_string(),
            )]),
            _ => CapsOutcome::NotReached,
        });
    }
    if let Some(user) = user {
        let position = brep.vertices.get(vertex).map(|v| v.position);
        let refusal = match position {
            Some(position) => user::out_of_range(user, fillet_surfaces_pre, vertex, position),
            None => Some(user::unavailable(
                vertex,
                "the corner vertex is missing".into(),
            )),
        };
        if let Some(refusal) = refusal {
            return Ok(CapsOutcome::Refused(vec![refusal]));
        }
    }
    // On any surgery error the snapshot restore inside the surgery has
    // already run; the next attempt starts from the same model.
    let rung = SetbackRung {
        vertex,
        n_sides: edge_indices.len(),
        fillet_surfaces_pre,
        tolerance,
        requested_continuity,
        classification,
        cap_presolve,
        commit_snapshot: brep.clone(),
        r_min,
        stations: user.map_or(&[], |u| u.stations.as_slice()),
        orders,
    };
    // A fitted-first record is written before the KP20 cap runs.
    let mut record = SetbackFitDiagnostic {
        vertex,
        kp20_decline: match (rung.fitted_first(), orders.strict) {
            _ if user.is_some() => {
                "not attempted: a user setback is served on the bridged borders".to_string()
            }
            (true, true) => "not attempted: the fitted cap is strict".to_string(),
            (true, false) => "not attempted: the fitted cap is preferred".to_string(),
            _ => String::new(),
        },
        attempts: Vec::new(),
        served: None,
        fairness: None,
    };
    let reason = match rung.climb(brep, &mut record, budget)? {
        Ok(served) => return Ok(CapsOutcome::Served(served)),
        Err(reason) if orders.caps.is_empty() => {
            debug_assert!(reason.is_empty());
            "only fitted caps keep a user setback, and the setback cap is strict".to_string()
        }
        Err(reason) => reason,
    };
    debug_assert_eq!(
        brep.content_digest(),
        rung.commit_snapshot.content_digest(),
        "declined setback caps left the corner changed"
    );
    trace_decline(vertex, &reason);
    let mut diagnostics = vec![setback_decline_diagnostic(&reason)];
    if !record.attempts.is_empty() {
        diagnostics.push(ApexConstructionDiagnostic::SetbackFit(record));
    }
    if orders.strict {
        diagnostics.push(match user {
            Some(_) => user::unavailable(vertex, reason),
            None => ApexConstructionDiagnostic::CornerCapUnavailable {
                vertex,
                construction: corner_cap.construction,
                reason,
            },
        });
        return Ok(CapsOutcome::Refused(diagnostics));
    }
    Ok(CapsOutcome::Declined {
        reason,
        diagnostics,
    })
}

impl SetbackRung<'_> {
    /// Whether the fits run before the KP20 cap, not after it.
    fn fitted_first(&self) -> bool {
        self.orders.caps.first() == Some(&CapRung::Fitted)
    }

    /// The caps of the request in order; the inner error is why none
    /// serves.
    ///
    /// A fan the KP20 cap leaves as a rival ([`RivalFan`]) serves when
    /// nothing after it is better: the ball and an admitted fit are, and a
    /// fit past the bound only when its own interior is fairer.
    fn climb(
        &self,
        brep: &mut BRep,
        record: &mut SetbackFitDiagnostic,
        budget: &mut Budget,
    ) -> Result<Result<InsertVertexBlendOutput, String>, String> {
        let mut declines: Vec<String> = Vec::new();
        let mut rival: Option<RivalFan> = None;
        let mut fan_tried = false;
        let mut climb = Climb::of(self.orders.caps.clone());
        while let Some(rung) = climb.next_rung() {
            if let Err(spent) = budget.spend(CapRung::LADDER) {
                climb.answered(spent);
                return Err(spent.to_string());
            }
            fan_tried |= rung == CapRung::Kp20;
            match rung {
                CapRung::RollingBall => match self.rolling_ball(brep) {
                    Ok(served) => {
                        climb.held();
                        climb.choose(rung);
                        let (infos, boundary, mut diagnostics) = served;
                        // Asked for first, no other cap has a record.
                        if self.orders.caps.first() != Some(&rung) {
                            diagnostics
                                .push(ApexConstructionDiagnostic::SetbackFit(record.clone()));
                        }
                        return Ok(Ok((infos, boundary, diagnostics)));
                    }
                    Err(why) => climb.declined(why),
                },
                CapRung::Kp20 => match self.kp20(brep, record) {
                    Ok(fan) => {
                        if fan.interior.near_fold() {
                            climb.declined(record.kp20_decline.clone());
                            declines.push(record.kp20_decline.clone());
                            rival = Some(fan);
                        } else if fan.model.is_none() {
                            let served = climb.settle(self.serve_fan(brep, &fan))?;
                            return Ok(Ok(with_record(served, record)));
                        } else {
                            climb.held();
                            rival = Some(fan);
                        }
                    }
                    Err(reason) => {
                        record.kp20_decline = reason.clone();
                        climb.declined(reason.clone());
                        declines.push(reason);
                    }
                },
                CapRung::Fitted => {
                    if let Some(fan) = &rival {
                        let better = self.fairer_fit(brep, record, fan, budget);
                        if let Some(served) = or_answer(&mut climb, better)? {
                            climb.held();
                            climb.choose(rung);
                            return Ok(Ok(served));
                        }
                        if !fan.interior.near_fold() {
                            climb.declined("no fit is better than the KP20 cap");
                            continue;
                        }
                    }
                    // Fits the KP20 step already ran (PK-612) are not rerun.
                    let ladder = self.fits_left(record, |_| true);
                    if ladder.is_empty() || (fan_tried && self.fitted_first()) {
                        climb.skipped("every fit was tried");
                        continue;
                    }
                    let step = self.fit(brep, record, &ladder, None, None, budget);
                    match or_answer(&mut climb, step)? {
                        RungStep::Served(served) => {
                            climb.served();
                            return Ok(Ok(served));
                        }
                        // The fits have tried the bridged border too
                        // (PK-618): no carve can serve.
                        RungStep::CarveDeclined(reason) => {
                            climb.declined(reason.clone());
                            declines.push(reason);
                            break;
                        }
                        RungStep::Declined(reason) => {
                            climb.declined(reason.clone());
                            declines.push(reason);
                        }
                    }
                }
            }
        }
        if let Some(mut fan) = rival
            && let Some(model) = fan.model.take()
        {
            *brep = model;
            climb.choose(CapRung::Kp20);
            let served = self.serve_fan(brep, &fan)?;
            return Ok(Ok(with_record(served, record)));
        }
        Ok(Err(declines.join("; ")))
    }

    fn surgery(
        &self,
        brep: &mut BRep,
        strategy: SetbackCapStrategy,
    ) -> Result<SetbackTopologyOutcome, SetbackDecline> {
        if crate::dispatch_overrides::setback_decline_forced() {
            return Err("forced decline (dispatch override)".into());
        }
        try_setback_boundary_surgery(
            brep,
            &self.commit_snapshot,
            self.vertex,
            self.fillet_surfaces_pre,
            self.tolerance,
            strategy,
            self.cap_presolve,
            self.stations,
        )
    }

    fn info(
        &self,
        face: popkern_core::topology::FaceHandle,
        method: CornerMethod,
        achieved: ContinuityLevel,
        provenance: Option<CornerSubPatchProvenance>,
    ) -> CornerPatchInfo {
        CornerPatchInfo {
            vertex: self.vertex,
            n_sides: self.n_sides,
            method,
            achieved_continuity: achieved,
            classification: self.classification,
            face,
            bridge_fallbacks: Vec::new(),
            overlap_remediated: false,
            relaxed_continuity_coplanarity: None,
            cap_sphere: None,
            sub_patch_provenance: provenance,
            setback_cap: true,
            exact_boundary_cap: false,
        }
    }
}

/// `result`, its spent budget closing `climb`.
fn or_answer<T>(
    climb: &mut Climb<CapRung>,
    result: Result<T, AttemptsExhausted>,
) -> Result<T, String> {
    result.map_err(|spent| {
        climb.answered(spent);
        spent.to_string()
    })
}

/// `served` with the fits' record, where a fit ran or a fan was measured
/// and no fit served.
fn with_record(
    (infos, boundary, mut diagnostics): InsertVertexBlendOutput,
    record: &SetbackFitDiagnostic,
) -> InsertVertexBlendOutput {
    let noted = !record.attempts.is_empty() || record.fairness.is_some();
    if record.served.is_none() && noted {
        diagnostics.push(ApexConstructionDiagnostic::SetbackFit(record.clone()));
    }
    (infos, boundary, diagnostics)
}

/// Validate a served KP20 surgery and build its corner records; a
/// validation failure restores the snapshot and is a hard error.
fn commit(
    brep: &mut BRep,
    snapshot: &BRep,
    outcome: &SetbackTopologyOutcome,
    info: impl Fn(popkern_core::topology::FaceHandle, usize) -> CornerPatchInfo,
) -> Result<InsertVertexBlendOutput, String> {
    if let Err(e) = brep.validate() {
        *brep = snapshot.clone();
        return Err(format!("setback vertex blend failed validation: {e}"));
    }
    let infos = outcome
        .cap_faces
        .iter()
        .enumerate()
        .map(|(s, &face)| info(face, s))
        .collect();
    Ok((infos, None, Vec::new()))
}

fn trace_decline(vertex: VertexHandle, reason: &str) {
    if popkern_core::trace::trace_enabled("corner-carve") {
        eprintln!("  [setback] declined at {vertex:?}: {reason}");
    }
}
