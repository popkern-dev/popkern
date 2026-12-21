//! Holes that name what they leave (PK-1415): the result of a tapped or
//! clearance hole is named from its operands, the body and every tool
//! the hole subtracted, as a boolean names its result under a tracking
//! context (`popkern_bool::name_from_operands`). The body's entities the
//! tools leave untouched keep their names; the rest, and the hole's own
//! faces and edges, are named by the operand entities they are pieces
//! of. Without it, every later feature picking a face or an edge of the
//! body declined: its entities carried no stable name.

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::history::TrackingContext;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::{ClearanceHoleOptions, HoleDepth, TapOptions, clearance_hole_cut, tapped_hole_cut};
use crate::FastenerError;
use crate::spec::ThreadSpec;

/// [`super::tapped_hole`], its result named from the body and the tools
/// it subtracted under `tracking`.
///
/// # Errors
///
/// As [`super::tapped_hole`]; nothing is named on failure.
#[allow(clippy::too_many_arguments)]
pub fn tapped_hole_tracked(
    body: &BRep,
    spec: &ThreadSpec,
    origin: Point3,
    direction: Vec3,
    depth: HoleDepth,
    options: &TapOptions,
    tracking: &mut TrackingContext,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let (mut result, tools) =
            tapped_hole_cut(body, spec, (origin, direction), depth, options, tolerance)?;
        name(&mut result, body, &tools, &tolerance, tracking);
        Ok(result)
    })
}

/// [`super::clearance_hole`], its result named from the body and the
/// tools it subtracted under `tracking`.
///
/// # Errors
///
/// As [`super::clearance_hole`]; nothing is named on failure.
#[allow(clippy::too_many_arguments)]
pub fn clearance_hole_tracked(
    body: &BRep,
    spec: &ThreadSpec,
    origin: Point3,
    direction: Vec3,
    depth: HoleDepth,
    options: &ClearanceHoleOptions,
    tracking: &mut TrackingContext,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let (mut result, tools) =
            clearance_hole_cut(body, spec, (origin, direction), depth, options, tolerance)?;
        name(&mut result, body, &tools, &tolerance, tracking);
        Ok(result)
    })
}

fn name(
    result: &mut BRep,
    body: &BRep,
    tools: &[BRep],
    tolerance: &Tolerance,
    tracking: &mut TrackingContext,
) {
    let tools: Vec<&BRep> = tools.iter().collect();
    popkern_bool::name_from_operands(result, body, &tools, tolerance, tracking);
}
