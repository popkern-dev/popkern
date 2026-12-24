//! Holes named by matching what they leave against the body and the tools
//! the hole subtracted (PK-1415), as naming schemes 1 to 8 named them.
//! Only a document stored under one of those is named this way, every
//! other hole from its history (`popkern_core::naming_from_history`).

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::naming::Minting;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::{ClearanceHoleOptions, HoleDepth, TapOptions, clearance_hole_cut, tapped_hole_cut};
use crate::FastenerError;
use crate::spec::ThreadSpec;

/// [`super::tapped_hole`], its result named from the body and the tools
/// it subtracted by matching.
///
/// # Errors
///
/// As [`super::tapped_hole`]; nothing is named on failure.
#[allow(clippy::too_many_arguments)]
pub fn tapped_hole_by_matching(
    body: &BRep,
    spec: &ThreadSpec,
    origin: Point3,
    direction: Vec3,
    depth: HoleDepth,
    options: &TapOptions,
    minting: Minting,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let (mut result, tools) =
            tapped_hole_cut(body, spec, (origin, direction), depth, options, tolerance)?;
        name(&mut result, body, &tools, &tolerance, minting);
        Ok(result)
    })
}

/// [`super::clearance_hole`], its result named from the body and the
/// tools it subtracted by matching.
///
/// # Errors
///
/// As [`super::clearance_hole`]; nothing is named on failure.
#[allow(clippy::too_many_arguments)]
pub fn clearance_hole_by_matching(
    body: &BRep,
    spec: &ThreadSpec,
    origin: Point3,
    direction: Vec3,
    depth: HoleDepth,
    options: &ClearanceHoleOptions,
    minting: Minting,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let (mut result, tools) =
            clearance_hole_cut(body, spec, (origin, direction), depth, options, tolerance)?;
        name(&mut result, body, &tools, &tolerance, minting);
        Ok(result)
    })
}

fn name(result: &mut BRep, body: &BRep, tools: &[BRep], tolerance: &Tolerance, minting: Minting) {
    let tools: Vec<&BRep> = tools.iter().collect();
    popkern_bool::name_by_matching(result, body, &tools, tolerance, minting);
}
