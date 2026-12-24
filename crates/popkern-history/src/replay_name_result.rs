//! A feature's result is named, whatever feature it is, in one place.
//!
//! What a feature draws (a sketch, an extrude, a primitive) it names as it
//! draws it, by role: the third wall of an extrude. What it makes of
//! bodies it was given is named here from the result's history
//! (`popkern_core::naming_from_history`), and so is a drawn body whose
//! feature left something unnamed. A document stored under naming scheme
//! 1 to 8 keeps the names its features matched themselves.

use popkern_core::naming::Minting;
use popkern_core::naming_from_history::name_from_history;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::replay_history::{Given, MadeOf, made_of};
use super::{ExecuteSideEffects, dispatch_feature};
use crate::error::ReplayError;
use crate::feature::Feature;
use crate::node::BodyId;
use crate::parameter::ParameterTable;
use crate::working_bodies::WorkingBodies;

/// The first naming scheme that names every feature's result (PK-1465).
const NAMES_EVERY_RESULT: u32 = 8;

/// Execute a single feature against the current BRep and name its result.
/// The arguments and errors are [`dispatch_feature`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn execute_feature(
    brep: &mut BRep,
    feature: &Feature,
    minting: Minting,
    tolerance: &Tolerance,
    body_breps: &mut WorkingBodies,
    param_table: &ParameterTable,
    exact_profiles: &crate::replay_exact_extrude::ExactProfileSet,
    merge_host: Option<BodyId>,
    certification: popkern_blend::ContinuityCertification,
) -> Result<ExecuteSideEffects, ReplayError> {
    let given = Given::take(brep);
    let mut effects = dispatch_feature(
        brep,
        feature,
        minting,
        tolerance,
        body_breps,
        param_table,
        exact_profiles,
        merge_host,
        certification,
    )?;
    given.answer(feature, brep, &mut effects, body_breps, tolerance);
    match minting.by_matching() {
        Some(minting) => {
            if minting.scheme >= NAMES_EVERY_RESULT && !fully_named(brep) {
                popkern_bool::name_by_matching(brep, given.body(), &[], tolerance, minting);
            }
        }
        None => {
            let drawn = match made_of(feature) {
                MadeOf::Recipe | MadeOf::Drawn | MadeOf::Approximated | MadeOf::Nothing => true,
                MadeOf::Bodies | MadeOf::MovedBodies => false,
            };
            if !(drawn && fully_named(brep)) {
                let operands = given.operands(feature, body_breps);
                let mut results = effects.results(brep);
                name_from_history(&mut results, &operands, minting.operation);
            }
        }
    }
    effects.report_imprint(brep);
    Ok(effects)
}

/// Whether every face, edge and vertex of `brep` has a name.
fn fully_named(brep: &BRep) -> bool {
    brep.faces.values().all(|f| f.name.is_some())
        && brep.edges.values().all(|e| e.name.is_some())
        && brep.vertices.values().all(|v| v.name.is_some())
}
