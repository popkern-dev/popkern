//! Shells, thickened sheets and offset solids: the features that move a
//! body's skin.

use popkern_core::naming::Minting;
use popkern_core::topology::BRep;

use super::ExecuteSideEffects;
use super::replay_fns::{resolve_param, to_shell_direction, to_shell_options};
use crate::error::ReplayError;
use crate::feature::Feature;
use crate::parameter::ParameterTable;
use crate::replay_report::FeatureEvidence;
use crate::resolve::resolve_faces;

/// Execute a shell, thicken or offset-solid `feature` on `brep`.
pub(super) fn execute(
    brep: &mut BRep,
    feature: &Feature,
    minting: Minting,
    param_table: &ParameterTable,
) -> Result<ExecuteSideEffects, ReplayError> {
    match feature {
        Feature::Shell {
            faces_to_remove,
            thickness,
            direction,
            join_style,
            trim_policy,
        } => {
            let thick = resolve_param(param_table, *thickness)?;
            let face_handles = resolve_faces(faces_to_remove, brep)?;
            let shell_dir = to_shell_direction(direction);
            let options = to_shell_options(join_style, trim_policy);
            let result = match minting.by_matching() {
                Some(minting) => popkern_shell::shell_by_matching(
                    brep,
                    thick,
                    shell_dir,
                    &face_handles,
                    &[],
                    &options,
                    minting,
                ),
                None => popkern_shell::shell(brep, thick, shell_dir, &face_handles, &[], &options),
            }
            .map_err(|e| ReplayError::FeatureFailed {
                label: "shell".into(),
                error: crate::failure::FeatureFailure::shell("shell", &e).into(),
            })?;
            let evidence = FeatureEvidence::shell(&result.warnings);
            *brep = result.brep;
            Ok(ExecuteSideEffects::reported(evidence))
        }
        Feature::Thicken {
            thickness,
            join_style,
            trim_policy,
            side,
        } => {
            let thick = resolve_param(param_table, *thickness)?;
            let side = match side {
                crate::feature::ThickenSideKind::Both => popkern_shell::types::ThickenSide::Both,
                crate::feature::ThickenSideKind::Outward => {
                    popkern_shell::types::ThickenSide::Outward
                }
                crate::feature::ThickenSideKind::Inward => {
                    popkern_shell::types::ThickenSide::Inward
                }
            };
            let result = popkern_shell::thicken::thicken_sided(
                brep,
                thick,
                side,
                &to_shell_options(join_style, trim_policy),
            )
            .map_err(|e| ReplayError::FeatureFailed {
                label: "thicken".into(),
                error: crate::failure::FeatureFailure::shell("thicken", &e).into(),
            })?;
            let evidence = FeatureEvidence::shell(&result.warnings);
            *brep = result.brep;
            Ok(ExecuteSideEffects::reported(evidence))
        }
        Feature::OffsetSolid {
            distance,
            join_style,
            trim_policy,
        } => {
            let dist = resolve_param(param_table, *distance)?;
            let result = popkern_shell::offset::offset_solid(
                brep,
                dist,
                &to_shell_options(join_style, trim_policy),
            )
            .map_err(|e| ReplayError::FeatureFailed {
                label: "offset_solid".into(),
                error: crate::failure::FeatureFailure::shell("offset_solid", &e).into(),
            })?;
            let evidence = FeatureEvidence::shell(&result.warnings);
            *brep = result.brep;
            Ok(ExecuteSideEffects::reported(evidence))
        }
        _ => Err(ReplayError::FeatureFailed {
            label: "shell".into(),
            error: crate::failure::FeatureFailure::other("not a shell feature".to_string()).into(),
        }),
    }
}
