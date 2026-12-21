//! The literal geometry of each feature rescaled when a document's raw
//! lengths open in metres (`document_migration`). A feature's numbers
//! mostly live in the parameter table, rescaled there; what follows are
//! the lengths written into the features themselves: plane and frame
//! origins, literal axes and points, analytic profiles, constraint
//! sketches, raw-body snapshots, general transforms, recipe setbacks.

use popkern_core::geometry::transform::Transform3;
use popkern_sketch::profile::{PathSegment, ProfileShape};

use crate::error::HistoryError;
use crate::feature::{AxisDesc, Feature};
use crate::feature_plane::SketchPlaneDesc;
use crate::feature_sketch::{ScalarBinding, SketchPayload};
use crate::parameter::ParameterId;

/// Rescale `feature`'s literal lengths by `k`; `scales` gives each
/// parameter's own factor (for per-instance overrides).
pub(crate) fn rescale_feature(
    feature: &mut Feature,
    k: f64,
    scales: &[(ParameterId, f64)],
) -> Result<(), HistoryError> {
    let point = |p: &mut [f64; 3]| p.iter_mut().for_each(|c| *c *= k);
    let axis = |a: &mut AxisDesc| {
        if let AxisDesc::Literal { origin, .. } = a {
            origin.iter_mut().for_each(|c| *c *= k);
        }
    };
    let overrides =
        |o: &mut popkern_math::hash::FastHashMap<usize, crate::pattern::InstanceOverride>| {
            for over in o.values_mut() {
                for (id, v) in over.param_overrides.iter_mut() {
                    *v *= scales.iter().find(|(p, _)| p == id).map_or(1.0, |s| s.1);
                }
            }
        };
    match feature {
        Feature::Sketch {
            plane, sketch_data, ..
        } => {
            if let SketchPlaneDesc::Custom { origin, .. } = plane {
                point(origin);
            }
            rescale_sketch(sketch_data, k)?;
        }
        Feature::RawBody { snapshot, .. } => {
            let scaled = snapshot
                .transform(&Transform3::scale_uniform(k))
                .map_err(|e| HistoryError::SerializeError(format!("raw body: {e}")))?;
            let mut scaled = scaled;
            scaled.tolerance = popkern_core::tolerance::Tolerance::default();
            **snapshot = scaled;
        }
        Feature::Transform {
            motion: crate::feature_transform::RigidMotionDesc::Matrix(m),
        } => {
            for row in m.iter_mut().take(3) {
                row[3] *= k;
            }
        }
        Feature::Split { keep: rule, .. }
        | Feature::KeepPieces { rule, .. }
        | Feature::SeparatePieces { rule, .. } => {
            if let crate::feature_pieces::PieceRule::Containing(p) = rule {
                point(p);
            }
        }
        Feature::Draft {
            neutral_plane: crate::feature_draft::NeutralPlaneDesc::Literal { origin, .. },
            ..
        } => point(origin),
        Feature::HelicalSweep { axis: a, .. }
        | Feature::TappedHole { axis: a, .. }
        | Feature::ClearanceHole { axis: a, .. }
        | Feature::Revolve { axis: a, .. } => axis(a),
        Feature::CircularPattern {
            axis: a,
            instance_overrides,
            ..
        } => {
            axis(a);
            overrides(instance_overrides);
        }
        Feature::LinearPattern {
            instance_overrides, ..
        }
        | Feature::CurvePattern {
            instance_overrides, ..
        } => overrides(instance_overrides),
        Feature::Mirror {
            plane: crate::pattern::MirrorPlaneDesc::Custom { origin, .. },
            ..
        } => point(origin),
        Feature::DriveRecess(desc) => match &mut desc.placement {
            crate::feature_drive::DrivePlacementDesc::Axis(a) => axis(a),
            crate::feature_drive::DrivePlacementDesc::Face { at: Some(p), .. } => point(p),
            crate::feature_drive::DrivePlacementDesc::Face { at: None, .. } => {}
        },
        Feature::Generative { spec } => spec.mm_per_unit /= k,
        Feature::Fillet { recipe, .. } => {
            if let Some(s) = recipe.setback.as_mut() {
                *s *= k;
            }
            for g in &mut recipe.end_setbacks {
                g.distance *= k;
            }
        }
        Feature::SeamHinge { seam, .. } => point(&mut seam.origin),
        Feature::Primitive(desc) => {
            point(&mut desc.frame.origin);
            rescale_primitive(&mut desc.shape, k);
        }
        // Every length of these lives in the parameter table, or is a
        // direction, a name or a measured query: listed so a new kind
        // must say where its lengths are.
        Feature::Transform { .. }
        | Feature::Draft { .. }
        | Feature::Mirror { .. }
        | Feature::Extrude { .. }
        | Feature::Chamfer { .. }
        | Feature::Boolean { .. }
        | Feature::NaryBoolean { .. }
        | Feature::Imprint { .. }
        | Feature::Shell { .. }
        | Feature::Thicken { .. }
        | Feature::DeleteFaces { .. }
        | Feature::OffsetFaces { .. }
        | Feature::RemoveFaces { .. }
        | Feature::OffsetSolid { .. }
        | Feature::Sweep { .. }
        | Feature::Loft { .. }
        | Feature::Pipe { .. }
        | Feature::Fastener { .. }
        | Feature::Hinge { .. }
        | Feature::LivingHinge { .. }
        | Feature::Reference { .. } => {}
    }
    Ok(())
}

/// A primitive's literal points.
fn rescale_primitive(shape: &mut crate::feature_primitive::PrimitiveShape, k: f64) {
    use crate::feature_primitive::PrimitiveShape as S;
    let p3 = |p: &mut [f64; 3]| p.iter_mut().for_each(|c| *c *= k);
    match shape {
        S::WirePolyline { points, .. } | S::WireSpline { points, .. } => {
            points.iter_mut().for_each(p3)
        }
        S::WireArc { start, via, end } => {
            p3(start);
            p3(via);
            p3(end);
        }
        S::SheetPolygon { points } => points
            .iter_mut()
            .for_each(|p| p.iter_mut().for_each(|c| *c *= k)),
        S::SheetNurbs { points, .. } => points.iter_mut().flatten().for_each(p3),
        _ => {}
    }
}

/// A sketch's lengths: an analytic profile's literals, or a constraint
/// sketch rescaled whole.
fn rescale_sketch(data: &mut SketchPayload, k: f64) -> Result<(), HistoryError> {
    match data {
        SketchPayload::Analytic(profile) => {
            let s = |b: &mut ScalarBinding| {
                if let ScalarBinding::Literal(v) = b {
                    *v *= k;
                }
            };
            let s2 = |p: &mut [ScalarBinding; 2]| p.iter_mut().for_each(s);
            profile.center.iter_mut().for_each(s);
            match &mut profile.shape {
                ProfileShape::Rect { width, height } => {
                    s(width);
                    s(height);
                }
                ProfileShape::Circle { radius } => s(radius),
                ProfileShape::Ellipse { rx, ry } => {
                    s(rx);
                    s(ry);
                }
                ProfileShape::Polygon { points } | ProfileShape::Spline { points, .. } => {
                    points.iter_mut().for_each(s2)
                }
                ProfileShape::Path { start, segments } => {
                    s2(start);
                    for seg in segments {
                        match seg {
                            PathSegment::Line { to } => s2(to),
                            PathSegment::Arc { via, to } => {
                                s2(via);
                                s2(to);
                            }
                            PathSegment::Conic { control, to, .. } => {
                                s2(control);
                                s2(to);
                            }
                            // Knots are parameters: a scaled net keeps them.
                            PathSegment::Spline { control, to, .. } => {
                                control.iter_mut().for_each(s2);
                                s2(to);
                            }
                        }
                    }
                }
            }
            Ok(())
        }
        SketchPayload::Constraint(json) => {
            let mut sketch: popkern_constraint::Sketch = serde_json::from_str(json)
                .map_err(|e| HistoryError::SerializeError(format!("constraint sketch: {e}")))?;
            sketch
                .scale_lengths(k)
                .map_err(|e| HistoryError::SerializeError(format!("constraint sketch: {e}")))?;
            *json = serde_json::to_string(&sketch)
                .map_err(|e| HistoryError::SerializeError(format!("constraint sketch: {e}")))?;
            Ok(())
        }
    }
}

#[cfg(test)]
#[path = "document_migration_features_tests.rs"]
mod tests;
