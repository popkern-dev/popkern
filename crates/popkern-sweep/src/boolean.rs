//! Boolean convenience wrappers for sweep/loft operations.
//!
//! Combines sweep/loft surface generation with boolean operations
//! (union, subtraction, intersection) against an existing BRep solid.

use popkern_bool::BoolOperation;
use popkern_core::geometry::NurbsCurve;
use popkern_core::history::TrackingContext;
use popkern_core::topology::BRep;

use crate::error::SweepError;
use crate::types::{LoftOptions, LoftSection, PipeRadius, SweepOptions, SweepProfile, SweepResult};

/// `body` combined with a `tool` made for it.
fn with_tool(body: &BRep, tool: BRep, operation: BoolOperation) -> Result<BRep, SweepError> {
    popkern_bool::boolean_with_tool(operation, body, tool)
        .map_err(|e| SweepError::Boolean(format!("{e}")))
}

/// Sweep a profile along a path and union with an existing solid.
pub fn sweep_add(
    brep: &BRep,
    profile: &SweepProfile,
    path: &NurbsCurve,
    options: &SweepOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("sweep add", &[popkern_core::topology::BodyKind::Solid])?;
        let swept = crate::sweep(profile, path, options, tracking)?;
        let result = with_tool(brep, swept.brep, BoolOperation::Union)?;
        Ok(SweepResult {
            brep: result,
            warnings: swept.warnings,
        })
    })
}

/// Sweep a profile along a path and subtract from an existing solid.
pub fn sweep_cut(
    brep: &BRep,
    profile: &SweepProfile,
    path: &NurbsCurve,
    options: &SweepOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("sweep cut", &[popkern_core::topology::BodyKind::Solid])?;
        let swept = crate::sweep(profile, path, options, tracking)?;
        let result = with_tool(brep, swept.brep, BoolOperation::Subtraction)?;
        Ok(SweepResult {
            brep: result,
            warnings: swept.warnings,
        })
    })
}

/// Sweep a profile along a path and intersect with an existing solid.
pub fn sweep_intersect(
    brep: &BRep,
    profile: &SweepProfile,
    path: &NurbsCurve,
    options: &SweepOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind(
            "sweep intersect",
            &[popkern_core::topology::BodyKind::Solid],
        )?;
        let swept = crate::sweep(profile, path, options, tracking)?;
        let result = with_tool(brep, swept.brep, BoolOperation::Intersection)?;
        Ok(SweepResult {
            brep: result,
            warnings: swept.warnings,
        })
    })
}

/// Loft through sections and union with an existing solid.
pub fn loft_add(
    brep: &BRep,
    sections: &[LoftSection],
    options: &LoftOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("loft add", &[popkern_core::topology::BodyKind::Solid])?;
        let lofted = crate::loft(sections, options, tracking)?;
        let result = with_tool(brep, lofted.brep, BoolOperation::Union)?;
        Ok(SweepResult {
            brep: result,
            warnings: lofted.warnings,
        })
    })
}

/// Loft through sections and subtract from an existing solid.
pub fn loft_cut(
    brep: &BRep,
    sections: &[LoftSection],
    options: &LoftOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("loft cut", &[popkern_core::topology::BodyKind::Solid])?;
        let lofted = crate::loft(sections, options, tracking)?;
        let result = with_tool(brep, lofted.brep, BoolOperation::Subtraction)?;
        Ok(SweepResult {
            brep: result,
            warnings: lofted.warnings,
        })
    })
}

/// Pipe along a path and union with an existing solid.
pub fn pipe_add(
    brep: &BRep,
    path: &NurbsCurve,
    radius: &PipeRadius,
    options: &SweepOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("pipe add", &[popkern_core::topology::BodyKind::Solid])?;
        let piped = crate::pipe(path, radius, options, tracking)?;
        let result = with_tool(brep, piped.brep, BoolOperation::Union)?;
        Ok(SweepResult {
            brep: result,
            warnings: piped.warnings,
        })
    })
}

/// Pipe along a path and subtract from an existing solid.
pub fn pipe_cut(
    brep: &BRep,
    path: &NurbsCurve,
    radius: &PipeRadius,
    options: &SweepOptions,
    tracking: Option<&mut TrackingContext>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!({
        brep.require_kind("pipe cut", &[popkern_core::topology::BodyKind::Solid])?;
        let piped = crate::pipe(path, radius, options, tracking)?;
        let result = with_tool(brep, piped.brep, BoolOperation::Subtraction)?;
        Ok(SweepResult {
            brep: result,
            warnings: piped.warnings,
        })
    })
}

#[cfg(test)]
#[path = "boolean_tests.rs"]
mod tests;
