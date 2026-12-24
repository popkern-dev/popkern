//! A feature's result always has names (PK-1465).
//!
//! Several operations served bodies with no names at all (thicken, face
//! deletion and offset, a solid offset's arcs, bolts, nuts, rods,
//! hinges), so no later feature could pick a face or edge of them. From
//! naming scheme 8 a result holding an unnamed face, edge or vertex is
//! named here by what each entity is a piece of on the feature's input,
//! and by its neighbours, as a boolean's result is.

use popkern_core::history::TrackingContext;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::replay_history::Given;
use super::{ExecuteSideEffects, dispatch_feature};
use crate::error::ReplayError;
use crate::feature::Feature;
use crate::node::BodyId;
use crate::parameter::ParameterTable;
use crate::working_bodies::WorkingBodies;

/// The first naming scheme that names every feature's result.
const NAMES_EVERY_RESULT: u32 = 8;

/// Execute a single feature against the current BRep and name whatever
/// its operation left unnamed. The arguments and errors are
/// [`dispatch_feature`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn execute_feature(
    brep: &mut BRep,
    feature: &Feature,
    tracking: &mut TrackingContext,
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
        tracking,
        tolerance,
        body_breps,
        param_table,
        exact_profiles,
        merge_host,
        certification,
    )?;
    given.answer(feature, brep, &mut effects, body_breps, tolerance);
    if tracking.naming_scheme >= NAMES_EVERY_RESULT && !fully_named(brep) {
        popkern_bool::name_from_operands(brep, given.body(), &[], tolerance, tracking);
    }
    Ok(effects)
}

/// Whether every face, edge and vertex of `brep` has a name.
fn fully_named(brep: &BRep) -> bool {
    brep.faces.values().all(|f| f.name.is_some())
        && brep.edges.values().all(|e| e.name.is_some())
        && brep.vertices.values().all(|v| v.name.is_some())
}
