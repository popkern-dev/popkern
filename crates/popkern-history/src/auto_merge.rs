//! Automatic boolean merge for Boss/Cut operations.
//!
//! When an operation's [`OperationMode`] is `Boss` or `Cut`, the tool body
//! produced by that feature should be automatically boolean-merged into the
//! host body.  This module provides the detection and execution logic.

use crate::working_bodies::WorkingBodies;

use popkern_core::history::TrackingContext;
use popkern_core::naming_resolve::{Resolution, ResolvedEntity, resolve_name};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use slotmap::SlotMap;

use crate::error::ReplayError;
use crate::failure::FeatureFailure;
use crate::feature::{Feature, OperationMode, SketchPlaneDesc};
use crate::node::{BodyId, FeatureId, FeatureNode};
use popkern_core::naming::EntityName;

/// Extract the [`OperationMode`] from a [`Feature`] variant.
///
/// Returns [`OperationMode::NewBody`] for variants that do not carry a mode
/// field (Sketch, Fillet, Chamfer, Boolean, Shell, Draft, Reference, and
/// pattern variants).
pub(crate) fn feature_mode(feature: &Feature) -> OperationMode {
    match feature {
        Feature::Extrude { mode, .. }
        | Feature::Sweep { mode, .. }
        | Feature::Loft { mode, .. }
        | Feature::Pipe { mode, .. }
        | Feature::HelicalSweep { mode, .. }
        | Feature::Revolve { mode, .. } => *mode,
        Feature::Sketch { .. }
        | Feature::Fastener { .. }
        | Feature::Primitive(_)
        | Feature::Hinge { .. }
        | Feature::SeamHinge { .. }
        | Feature::LivingHinge { .. }
        | Feature::TappedHole { .. }
        | Feature::ClearanceHole { .. }
        | Feature::DriveRecess(_)
        | Feature::RawBody { .. }
        | Feature::Fillet { .. }
        | Feature::Chamfer { .. }
        | Feature::Boolean { .. }
        | Feature::Split { .. }
        | Feature::NaryBoolean { .. }
        | Feature::Imprint { .. }
        | Feature::KeepPieces { .. }
        | Feature::SeparatePieces { .. }
        | Feature::Transform { .. }
        | Feature::Shell { .. }
        | Feature::Generative { .. }
        | Feature::Thicken { .. }
        | Feature::OffsetSolid { .. }
        | Feature::Draft { .. }
        | Feature::RemoveFaces { .. }
        | Feature::DeleteFaces { .. }
        | Feature::OffsetFaces { .. }
        | Feature::Reference { .. }
        | Feature::LinearPattern { .. }
        | Feature::CircularPattern { .. }
        | Feature::CurvePattern { .. }
        | Feature::Mirror { .. } => OperationMode::NewBody,
    }
}

/// Detect the host body for an auto-merge operation.
///
/// Traces through the feature tree to find which body the given feature's
/// tool body should merge into:
///
/// 1. Get the feature's body ID.
/// 2. Find the Sketch feature that created this body (scan features for a
///    Sketch assigned to the same body).
/// 3. If the Sketch has `plane: SketchPlaneDesc::OnFace(face_name)`, resolve
///    which body owns that face.
/// 4. Return that body ID.
///
/// Returns `None` if no suitable host body can be found (e.g. the sketch is
/// on a reference plane rather than a model face, or no sketch exists for the
/// body).
pub(crate) fn detect_host_body(
    feature_id: FeatureId,
    features: &SlotMap<FeatureId, FeatureNode>,
    body_breps: &WorkingBodies,
) -> Option<BodyId> {
    // Ascending id: the first body resolving the face wins, so the
    // scan order must not be hash order (PK-525).
    let mut bodies: Vec<(BodyId, &BRep)> = body_breps.iter().map(|(b, brep)| (*b, brep)).collect();
    bodies.sort_by_key(|(b, _)| b.0);
    detect_host_body_among(feature_id, features, bodies)
}

/// The body whose BRep resolves an on-face sketch plane's face — the
/// host a seed chain's on-face sketch (and the extrude after it) must
/// resolve against when replayed into a fresh body.
pub(crate) fn host_for_sketch_plane(
    plane: &SketchPlaneDesc,
    body_breps: &WorkingBodies,
) -> Option<BodyId> {
    let face_name = match plane {
        SketchPlaneDesc::OnFace(name) | SketchPlaneDesc::OnFaceOffset(name, _) => name,
        _ => return None,
    };
    let mut bodies: Vec<&BodyId> = body_breps.keys().collect();
    bodies.sort_by_key(|b| b.0);
    bodies.into_iter().copied().find(|bid| {
        body_breps.get(bid).is_some_and(|brep| {
            matches!(
                resolve_name(face_name, brep),
                Resolution::Exact(ResolvedEntity::Face(_)) | Resolution::Split(_)
            )
        })
    })
}

/// The body whose BRep resolves an extrude's up-to / offset target
/// (surface or vertex), or a revolve's up-to face — the host such a
/// feature is built against and, for a Boss/Cut, merges into. `None`
/// for blind ends.
pub(crate) fn host_for_extrude_target(
    feature: &Feature,
    own_body: BodyId,
    body_breps: &WorkingBodies,
) -> Option<BodyId> {
    let (end_condition, second_direction) = match feature {
        Feature::Extrude {
            end_condition,
            second_direction,
            ..
        } => (end_condition, second_direction),
        Feature::Revolve {
            end_condition: crate::feature::RevolveEnd::UpToSurface { face },
            ..
        } => return owner_of(face, own_body, body_breps),
        _ => return None,
    };
    let target = |end: &crate::feature::ExtrudeEnd| -> Option<EntityName> {
        match end {
            crate::feature::ExtrudeEnd::UpToSurface { face }
            | crate::feature::ExtrudeEnd::OffsetFromSurface { face, .. } => Some(face.clone()),
            crate::feature::ExtrudeEnd::UpToVertex { vertex } => Some(vertex.clone()),
            _ => None,
        }
    };
    let name = target(end_condition).or_else(|| {
        second_direction
            .as_ref()
            .and_then(|s| target(&s.end_condition))
    })?;
    owner_of(&name, own_body, body_breps)
}

/// The first body (by id) other than `own_body` whose BRep resolves
/// `name`.
fn owner_of(name: &EntityName, own_body: BodyId, body_breps: &WorkingBodies) -> Option<BodyId> {
    let mut bodies: Vec<&BodyId> = body_breps.keys().collect();
    bodies.sort_by_key(|b| b.0);
    bodies.into_iter().copied().find(|bid| {
        *bid != own_body
            && body_breps
                .get(bid)
                .is_some_and(|brep| !matches!(resolve_name(name, brep), Resolution::NotFound))
    })
}

/// [`detect_host_body`] over any collection of live bodies.
pub(crate) fn detect_host_body_among<'a>(
    feature_id: FeatureId,
    features: &SlotMap<FeatureId, FeatureNode>,
    bodies: impl IntoIterator<Item = (BodyId, &'a BRep)>,
) -> Option<BodyId> {
    let node = features.get(feature_id)?;
    let body = node.body;

    // Find the Sketch feature that created this body.
    let sketch_face_name = features.values().find_map(|n| {
        if n.body != body {
            return None;
        }
        match &n.feature {
            Feature::Sketch {
                plane: SketchPlaneDesc::OnFace(face_name),
                ..
            } => Some(face_name.clone()),
            Feature::Sketch {
                plane: SketchPlaneDesc::OnFaceOffset(face_name, _),
                ..
            } => Some(face_name.clone()),
            _ => None,
        }
    })?;

    // Find which body owns the referenced face by checking all body BReps.
    for (bid, brep) in bodies {
        if bid == body {
            continue; // skip the feature's own body
        }
        match resolve_name(&sketch_face_name, brep) {
            Resolution::Exact(ResolvedEntity::Face(_)) | Resolution::Split(_) => return Some(bid),
            _ => {}
        }
    }

    None
}

/// Execute the boolean merge of a tool body into a host body.
///
/// Removes both bodies' BReps from `body_breps`, performs the boolean
/// operation (Union for Boss, Subtraction for Cut), and inserts the result
/// back under the host body key.  The tool body is consumed (not re-inserted).
///
/// # Errors
///
/// Returns [`ReplayError`] if either body's BRep is missing or the boolean
/// operation itself fails.
pub(crate) fn execute_auto_merge(
    mode: OperationMode,
    tool_body: BodyId,
    host_body: BodyId,
    body_breps: &mut WorkingBodies,
    ctx: &mut TrackingContext,
    tolerance: &Tolerance,
) -> Result<(), ReplayError> {
    let tool_brep = body_breps
        .remove(&tool_body)
        .ok_or_else(|| ReplayError::FeatureFailed {
            label: "auto_merge".into(),
            error: format!("tool body {tool_body:?} has no BRep").into(),
        })?;

    let host_brep = body_breps
        .remove(&host_body)
        .ok_or_else(|| ReplayError::FeatureFailed {
            label: "auto_merge".into(),
            error: format!("host body {host_body:?} has no BRep").into(),
        })?;

    let bool_op = match mode {
        OperationMode::Boss => popkern_bool::BoolOperation::Union,
        OperationMode::Cut => popkern_bool::BoolOperation::Subtraction,
        OperationMode::NewBody => {
            // Should not be called with NewBody — put both bodies back.
            body_breps.insert(host_body, host_brep);
            body_breps.insert(tool_body, tool_brep);
            return Ok(());
        }
    };

    // A cut's tool faces, to tell afterwards whether any reached the
    // result (empty for a boss: a union that adds nothing is a
    // touching or contained boss, not a silent no-op).
    // The host is kept for a cut so a flush contact can be judged by
    // volume (`cut_removed_nothing`).
    let cut_witness = match mode {
        OperationMode::Cut => Some(CutWitness {
            tool_faces: face_names(&tool_brep),
            host_faces: face_names(&host_brep),
            host: host_brep.clone(),
        }),
        _ => None,
    };

    let result = popkern_bool::boolean(bool_op, host_brep, tool_brep, *tolerance, Some(ctx))
        .map_err(|e| ReplayError::FeatureFailed {
            label: "auto_merge".into(),
            error: e.to_string().into(),
        })?;

    if let Some(witness) = &cut_witness
        && witness.removed_nothing(&result, tolerance)
    {
        return Err(ReplayError::FeatureFailed {
            label: "auto_merge".into(),
            error: Box::new(FeatureFailure::CutRemovedNothing {
                tool_faces: witness.tool_faces.len(),
            }),
        });
    }

    body_breps.insert(host_body, result);
    // tool body is consumed — NOT re-inserted

    Ok(())
}

/// The stable names of `brep`'s faces.
fn face_names(brep: &BRep) -> Vec<EntityName> {
    brep.faces
        .values()
        .filter_map(|f| f.name.and_then(|id| brep.name_pool.get(id).cloned()))
        .collect()
}

/// What a cut's result is judged against: the tool's and the host's
/// face names, and the host itself.
struct CutWitness {
    tool_faces: Vec<EntityName>,
    host_faces: Vec<EntityName>,
    host: BRep,
}

impl CutWitness {
    /// Whether a cut's `result` is its host unchanged.
    ///
    /// Removing material bounds the removed region with tool surface
    /// that was inside the host, so a result face descends from a tool
    /// face, or else the tool swallowed a whole piece of the host and
    /// a solid is gone. A result face descending from the tool alone
    /// is such new boundary; no face descending from the tool at all
    /// means every host piece lies wholly outside it. Faces descending
    /// from both a tool face and a host face are flush contacts (the
    /// tool resting on a face, its disc imprinted there) or a removal
    /// flush with a host face (a boss cut off level with the face
    /// round it): only the volumes tell those apart. A tool with no
    /// named faces is never judged, nor is a body whose volume cannot
    /// be measured.
    fn removed_nothing(&self, result: &BRep, tolerance: &Tolerance) -> bool {
        if self.tool_faces.is_empty()
            || result.solid_regions().len() < self.host.solid_regions().len()
        {
            return false;
        }
        let descends =
            |id, names: &[EntityName]| names.iter().any(|t| result.name_pool.descends(id, t));
        let mut flush = false;
        for id in result.faces.values().filter_map(|f| f.name) {
            if descends(id, &self.tool_faces) {
                if !descends(id, &self.host_faces) {
                    return false;
                }
                flush = true;
            }
        }
        if !flush {
            return true;
        }
        match (
            popkern_measure::body_volume(&self.host, tolerance),
            popkern_measure::body_volume(result, tolerance),
        ) {
            // Relative to the body: a measurement's own error is far
            // below it, any cut a user means is far above it.
            (Ok(before), Ok(after)) => (before - after).abs() <= 1e-6 * before.abs(),
            _ => false,
        }
    }
}
