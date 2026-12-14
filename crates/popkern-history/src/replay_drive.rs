//! Replay of [`Feature::DriveRecess`](crate::feature::Feature::DriveRecess)
//! through [`popkern_fastener::drive`] (PK-1414).

use popkern_core::geometry::Point3;
use popkern_core::history::TrackingContext;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_fastener::drive::{drive_axis_on_face, drive_recess};
use popkern_fastener::{DriveRecessOptions, DriveSpec, FastenerError};

use crate::error::ReplayError;
use crate::feature_drive::{DrivePlacementDesc, DriveRecessDesc};
use crate::parameter::{ParameterId, ParameterTable};
use crate::replay::replay_fastener::millimetre_of;
use crate::replay::replay_fns::resolve_param;
use crate::replay_side_effects::ExecuteSideEffects;
use crate::resolve::{resolve_axis, resolve_face};

/// Cut the recess into `brep`.
pub(super) fn execute(
    desc: &DriveRecessDesc,
    brep: &mut BRep,
    tracking: &mut TrackingContext,
    tolerance: &Tolerance,
    table: &ParameterTable,
) -> Result<ExecuteSideEffects, ReplayError> {
    let optional = |id: Option<ParameterId>| id.map(|id| resolve_param(table, id)).transpose();
    let spec = DriveSpec {
        style: desc.style,
        size: resolve_param(table, desc.size)?,
        width: optional(desc.width)?,
        pin: desc.pin,
        millimetre: millimetre_of(table, desc.size),
    };
    let options = DriveRecessOptions {
        depth: optional(desc.depth)?,
        clearance: resolve_param(table, desc.clearance)?,
        angle: resolve_param(table, desc.angle)?,
    };
    let (origin, direction) = match &desc.placement {
        DrivePlacementDesc::Axis(axis) => resolve_axis(axis, brep)?,
        DrivePlacementDesc::Face { face, at } => {
            let face = resolve_face(face, brep)?;
            let near = at.map(|[x, y, z]| Point3::new(x, y, z));
            drive_axis_on_face(brep, face, near, *tolerance).map_err(|e| failed(&e))?
        }
    };
    *brep = drive_recess(
        brep,
        &spec,
        origin,
        direction,
        &options,
        *tolerance,
        Some(tracking),
    )
    .map_err(|e| failed(&e))?;
    Ok(ExecuteSideEffects::empty())
}

fn failed(e: &FastenerError) -> ReplayError {
    ReplayError::FeatureFailed {
        label: "drive_recess".into(),
        error: crate::failure::FeatureFailure::other(e.to_string()).into(),
    }
}
