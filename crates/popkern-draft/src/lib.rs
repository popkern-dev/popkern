#![warn(missing_docs)]
//! popkern-draft: Draft/taper operations for the popkern BRep kernel.
//!
//! Provides [`draft_faces`] and [`draft_face`] for applying draft angles
//! to BRep faces, used in mold design to ensure parts can be withdrawn
//! from the mold. Also provides [`draft_parting_line`] for split-direction
//! drafts.

pub mod adjacent;
pub mod error;
pub mod modify;
pub mod neutral;
pub mod parting;
pub mod recompute;
mod ridge;
mod ridge_hub;
pub mod surface;
pub mod topology;
pub mod transition;
pub mod types;

pub use error::{DraftError, DraftWarning};
pub use modify::modify_draft_angle;
pub use parting::draft_parting_line;
pub use types::*;

use popkern_core::geometry::Vec3;
use popkern_core::history::TrackingContext;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// Apply draft angles to the specified faces of a BRep solid.
///
/// Each [`DraftSpec`] identifies a face, a draft angle, and a pull direction.
/// The face surface is rotated about the neutral line by the draft angle,
/// and adjacent edges and vertices are recomputed.
///
/// # Errors
///
/// Returns [`DraftError`] if no specs are provided, a face is invalid,
/// or the draft angle exceeds the maximum.
pub fn draft_faces(
    brep: &BRep,
    specs: &[DraftSpec],
    options: &DraftOptions,
    tolerance: Tolerance,
    tracking: Option<&mut TrackingContext>,
) -> Result<DraftResult, DraftError> {
    popkern_core::kept_report!({
        brep.require_kind("draft", &[popkern_core::topology::BodyKind::Solid])?;
        if specs.is_empty() {
            return Err(DraftError::EmptySpecs);
        }

        // Validate angles and faces.
        for spec in specs {
            if spec.angle.abs() > options.max_angle {
                return Err(DraftError::AngleTooLarge {
                    angle: spec.angle,
                    max: options.max_angle,
                });
            }
            if !brep.faces.contains_key(spec.face) {
                return Err(DraftError::InvalidFace(format!(
                    "face {:?} not in BRep",
                    spec.face
                )));
            }
        }

        // Stage 1: Compute neutral lines for each face.
        let mut neutral_lines = Vec::new();
        for spec in specs {
            let nl = neutral::compute_neutral_line(
                brep,
                spec.face,
                &spec.neutral,
                &spec.pull_direction,
                &tolerance,
            )?;
            neutral_lines.push(nl);
        }

        // Stage 2: Compute drafted surfaces.
        let mut drafted_surfaces = popkern_math::hash::FastHashMap::default();
        for (i, spec) in specs.iter().enumerate() {
            let new_surface = surface::compute_drafted_surface(
                brep,
                spec.face,
                &neutral_lines[i],
                spec.angle,
                &spec.angle_variation,
                &spec.pull_direction,
                options,
                &tolerance,
            )?;
            drafted_surfaces.insert(spec.face, new_surface);
        }

        // Stages 3-4: Apply topology modifications (clone, surface replacement,
        // vertex/edge recomputation, adjacent face handling).
        let (mut result_brep, mut warnings) =
            topology::apply_draft_topology(brep, &drafted_surfaces, options, &tolerance)?;
        if let Some(face) = consumed_face(brep, &result_brep) {
            // A strip between two drafted faces that meet across it: the
            // draft of the body with the strip collapsed to their ridge; a
            // face whose drafted sides meet in ridges crossing at one hub
            // (a cross rib's top): collapsed to those ridges.
            let ridged = ridge::collapse_consumed_strip(brep, face, &drafted_surfaces)
                .or_else(|| ridge_hub::collapse_consumed_to_hub(brep, face, &drafted_surfaces))
                .and_then(|collapsed| {
                    let (body, more) = topology::apply_draft_topology(
                        &collapsed,
                        &drafted_surfaces,
                        options,
                        &tolerance,
                    )
                    .ok()?;
                    (consumed_face(&collapsed, &body).is_none() && body.validate_all().is_empty())
                        .then_some((body, more))
                });
            let Some((body, more)) = ridged else {
                return Err(DraftError::FaceConsumed { face });
            };
            result_brep = body;
            warnings = more;
            warnings.push(DraftWarning::FaceConsumedToRidge { face });
        }

        // Assign stable names when tracking is active.
        // Draft modifies faces in place (tilts surfaces), so all faces are Modified.
        if let Some(ctx) = tracking {
            assign_draft_names(&mut result_brep, ctx, specs);
        }

        Ok(DraftResult {
            brep: result_brep,
            warnings,
        })
    })
}

/// A planar face whose boundary the draft turned inside out: its
/// loop's area normal (Newell, over its vertices) reversed against the
/// same loop before the draft, or collapsed. The recomputed vertices of
/// a face the drafted walls cross before reaching lie past each other.
fn consumed_face(before: &BRep, after: &BRep) -> Option<popkern_core::topology::FaceHandle> {
    use popkern_core::geometry::Vec3;
    let newell = |brep: &BRep, face| {
        let pts = brep.face_outer_loop_positions(face);
        let mut n = Vec3::new(0.0, 0.0, 0.0);
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            n = n + Vec3::new(
                (p.y - q.y) * (p.z + q.z),
                (p.z - q.z) * (p.x + q.x),
                (p.x - q.x) * (p.y + q.y),
            );
        }
        n
    };
    after.faces.iter().find_map(|(fh, f)| {
        let planar = matches!(
            f.surface.as_ref().map(|s| &s.geometry),
            Some(popkern_core::geometry::surface::SurfaceGeometry::Plane { .. })
        );
        if !planar || !before.faces.contains_key(fh) {
            return None;
        }
        let (was, now) = (newell(before, fh), newell(after, fh));
        let scale = was.length();
        (scale > 0.0 && was.dot(&now) <= 1e-9 * scale * scale).then_some(fh)
    })
}

/// Convenience wrapper to draft a single face.
///
/// Equivalent to calling [`draft_faces`] with one [`DraftSpec`] and
/// default [`DraftOptions`].
///
/// # Errors
///
/// Returns [`DraftError`] if the face is invalid or the angle is too large.
pub fn draft_face(
    brep: &BRep,
    face: FaceHandle,
    angle: f64,
    pull_direction: Vec3,
    neutral: NeutralReference,
    tolerance: Tolerance,
    tracking: Option<&mut TrackingContext>,
) -> Result<DraftResult, DraftError> {
    popkern_core::kept_report!({
        brep.require_kind("draft", &[popkern_core::topology::BodyKind::Solid])?;
        draft_faces(
            brep,
            &[DraftSpec {
                face,
                angle,
                pull_direction,
                neutral,
                angle_variation: AngleVariation::Constant,
            }],
            &DraftOptions::default(),
            tolerance,
            tracking,
        )
    })
}

/// Assign stable names to drafted faces.
///
/// Draft modifies existing faces in place (tilts their surfaces), so all
/// drafted faces get `Modified` names with their original face name as
/// ancestor. The old→new mapping is recorded via `record_modified`.
fn assign_draft_names(brep: &mut BRep, ctx: &mut TrackingContext, specs: &[DraftSpec]) {
    use popkern_core::naming::{EntityName, EntityRole, RoleCategory};
    use popkern_core::naming_criteria::{GeometricCriteria, capture_face};

    for (i, spec) in specs.iter().enumerate() {
        if !brep.faces.contains_key(spec.face) {
            continue;
        }

        // Resolve the existing name (if any) to an EntityName for tracking.
        let old_name = brep.faces[spec.face]
            .name
            .and_then(|nid| brep.name_pool.get(nid).cloned());

        let ancestors: Vec<_> = brep.faces[spec.face].name.into_iter().collect();
        let new_name = EntityName {
            operation: ctx.operation,
            role: EntityRole {
                category: RoleCategory::Modified,
                index: i as u32,
            },
            ancestors,
        };
        let criteria = capture_face(brep, spec.face).map(GeometricCriteria::Face);
        let name_id = brep.name_pool.intern(new_name.clone(), criteria);
        brep.faces[spec.face].name = Some(name_id);

        // Record as modified (old→new) when the face had a prior name,
        // otherwise record as generated.
        if let Some(old) = old_name {
            ctx.record_modified(old, new_name);
        } else {
            ctx.record_generated(new_name);
        }
    }
}

#[cfg(test)]
#[path = "lib_edge_case_tests.rs"]
mod edge_case_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use popkern_core::geometry::Vec3;
    use popkern_core::tolerance::Tolerance;
    use popkern_core::topology::BRep;

    fn tol() -> Tolerance {
        Tolerance::default()
    }

    #[test]
    fn draft_empty_specs_returns_error() {
        let brep = BRep::unit_cube(tol()).unwrap();
        let result = draft_faces(&brep, &[], &DraftOptions::default(), tol(), None);
        assert!(matches!(result, Err(DraftError::EmptySpecs)));
    }

    #[test]
    fn draft_angle_too_large_returns_error() {
        let brep = BRep::unit_cube(tol()).unwrap();
        let face = brep.faces.keys().next().unwrap();
        let specs = vec![DraftSpec {
            face,
            angle: 1.0, // > pi/4
            pull_direction: Vec3::new(0.0, 0.0, 1.0),
            neutral: NeutralReference::Auto,
            angle_variation: AngleVariation::Constant,
        }];
        let result = draft_faces(&brep, &specs, &DraftOptions::default(), tol(), None);
        assert!(matches!(result, Err(DraftError::AngleTooLarge { .. })));
    }

    #[test]
    fn draft_invalid_face_returns_error() {
        let brep = BRep::unit_cube(tol()).unwrap();
        let specs = vec![DraftSpec {
            face: Default::default(),
            angle: 0.1,
            pull_direction: Vec3::new(0.0, 0.0, 1.0),
            neutral: NeutralReference::Auto,
            angle_variation: AngleVariation::Constant,
        }];
        let result = draft_faces(&brep, &specs, &DraftOptions::default(), tol(), None);
        assert!(matches!(result, Err(DraftError::InvalidFace(_))));
    }

    #[test]
    fn draft_cube_face_produces_result() {
        let brep = BRep::unit_cube(tol()).unwrap();
        let face = brep.faces.keys().next().unwrap();
        let specs = vec![DraftSpec {
            face,
            angle: 0.087, // ~5 degrees
            pull_direction: Vec3::new(0.0, 0.0, 1.0),
            neutral: NeutralReference::Auto,
            angle_variation: AngleVariation::Constant,
        }];
        let result = draft_faces(&brep, &specs, &DraftOptions::default(), tol(), None);
        assert!(result.is_ok(), "draft failed: {:?}", result.err());
        assert_eq!(result.unwrap().brep.faces.len(), 6);
    }

    #[test]
    fn draft_face_convenience_matches_draft_faces() {
        let brep = BRep::unit_cube(tol()).unwrap();
        let face = brep.faces.keys().next().unwrap();
        let pull = Vec3::new(0.0, 0.0, 1.0);
        let angle = 0.087;

        let result1 = draft_face(
            &brep,
            face,
            angle,
            pull,
            NeutralReference::Auto,
            tol(),
            None,
        );
        let result2 = draft_faces(
            &brep,
            &[DraftSpec {
                face,
                angle,
                pull_direction: pull,
                neutral: NeutralReference::Auto,
                angle_variation: AngleVariation::Constant,
            }],
            &DraftOptions::default(),
            tol(),
            None,
        );

        assert!(result1.is_ok());
        assert!(result2.is_ok());
        let r1 = result1.unwrap();
        let r2 = result2.unwrap();
        assert_eq!(r1.brep.faces.len(), r2.brep.faces.len());
        assert_eq!(r1.brep.vertices.len(), r2.brep.vertices.len());
    }
}
