use super::*;
use crate::OperationMode;
use crate::feature_extrude::RevolveEnd;
use crate::feature_pieces::PieceRule;
use crate::feature_primitive::{PrimitiveDesc, PrimitiveFrame, PrimitiveShape};
use crate::feature_sketch::AnalyticSketchDesc;
use crate::feature_transform::RigidMotionDesc;
use crate::pattern::MirrorPlaneDesc;
use popkern_core::tolerance::Tolerance;

const K: f64 = 1e-3;

fn migrated(mut f: Feature) -> Feature {
    rescale_feature(&mut f, K, &[]).expect("migrates");
    f
}

fn close(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| (x - y).abs() <= 1e-15 * y.abs().max(1.0))
}

/// A sketch on a custom plane: its origin scales, its normal is kept;
/// an analytic profile's literal sizes and centre scale, a parameter
/// binding is left to the table.
#[test]
fn a_sketch_scales_its_plane_origin_and_profile_literals() {
    let f = migrated(Feature::Sketch {
        plane: SketchPlaneDesc::Custom {
            origin: [10.0, 20.0, 30.0],
            normal: [0.0, 0.0, 1.0],
        },
        sketch_data: SketchPayload::Analytic(AnalyticSketchDesc {
            shape: ProfileShape::Rect {
                width: ScalarBinding::Literal(40.0),
                height: ScalarBinding::Literal(20.0),
            },
            center: [ScalarBinding::Literal(5.0), ScalarBinding::Literal(-5.0)],
        }),
    });
    let Feature::Sketch {
        plane: SketchPlaneDesc::Custom { origin, normal },
        sketch_data: SketchPayload::Analytic(p),
    } = f
    else {
        panic!("shape kept");
    };
    assert!(close(&origin, &[0.01, 0.02, 0.03]) && normal == [0.0, 0.0, 1.0]);
    let ProfileShape::Rect {
        width: ScalarBinding::Literal(w),
        height: ScalarBinding::Literal(h),
    } = p.shape
    else {
        panic!("rect kept");
    };
    assert!(close(&[w, h], &[0.04, 0.02]));
    assert_eq!(
        p.center,
        [
            ScalarBinding::Literal(5.0 * K),
            ScalarBinding::Literal(-5.0 * K)
        ]
    );
}

/// A constraint sketch is rescaled whole through its own solver model.
#[test]
fn a_constraint_sketch_scales_through_the_solver_model() {
    let mut sketch = popkern_constraint::Sketch::new();
    let a = sketch.add_point(0.0, 0.0);
    let b = sketch.add_point(30.0, 0.0);
    sketch.add_constraint(popkern_constraint::constraint::Constraint::Distance(
        a, b, 30.0,
    ));
    let json = serde_json::to_string(&sketch).expect("json");
    let Feature::Sketch {
        sketch_data: SketchPayload::Constraint(json),
        ..
    } = migrated(Feature::Sketch {
        plane: SketchPlaneDesc::XY,
        sketch_data: SketchPayload::Constraint(json),
    })
    else {
        panic!("kept");
    };
    let back: popkern_constraint::Sketch = serde_json::from_str(&json).expect("reads");
    let pb = back.point_position(b).expect("b");
    assert!(close(&[pb.0, pb.1], &[0.03, 0.0]), "{pb:?}");
}

/// A general transform's translation scales, its rotation is kept.
#[test]
fn a_matrix_transform_scales_its_translation() {
    let m = [
        [0.0, -1.0, 0.0, 5.0],
        [1.0, 0.0, 0.0, 6.0],
        [0.0, 0.0, 1.0, 7.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let Feature::Transform {
        motion: RigidMotionDesc::Matrix(out),
    } = migrated(Feature::Transform {
        motion: RigidMotionDesc::Matrix(m),
    })
    else {
        panic!("kept");
    };
    assert!(close(
        &[out[0][3], out[1][3], out[2][3]],
        &[5e-3, 6e-3, 7e-3]
    ));
    assert_eq!((out[0][1], out[1][0], out[3][3]), (-1.0, 1.0, 1.0));
}

/// Literal points and axes: a piece rule's point, a revolve axis's
/// origin (its direction kept), a mirror plane's origin, a primitive's
/// frame and wire points, a fillet's setbacks.
#[test]
fn literal_points_axes_and_setbacks_scale() {
    let Feature::KeepPieces {
        rule: PieceRule::Containing(p),
    } = migrated(Feature::KeepPieces {
        rule: PieceRule::Containing([1.0, 2.0, 3.0]),
    })
    else {
        panic!("kept");
    };
    assert!(close(&p, &[1e-3, 2e-3, 3e-3]));

    let face = popkern_core::naming::EntityName {
        operation: popkern_core::naming::OperationId(1),
        role: popkern_core::naming::EntityRole {
            category: popkern_core::naming::RoleCategory::Generated,
            index: 0,
        },
        ancestors: Vec::new(),
    };
    let Feature::Revolve {
        axis: AxisDesc::Literal { origin, direction },
        ..
    } = migrated(Feature::Revolve {
        face,
        axis: AxisDesc::Literal {
            origin: [4.0, 0.0, 0.0],
            direction: [0.0, 1.0, 0.0],
        },
        end_condition: RevolveEnd::FullCircle,
        mode: OperationMode::NewBody,
    })
    else {
        panic!("kept");
    };
    assert!(close(&origin, &[4e-3, 0.0, 0.0]) && direction == [0.0, 1.0, 0.0]);

    let Feature::Mirror {
        plane: MirrorPlaneDesc::Custom { origin, .. },
        ..
    } = migrated(Feature::Mirror {
        seed_features: vec![],
        plane: MirrorPlaneDesc::Custom {
            origin: [0.0, 0.0, 9.0],
            normal: [0.0, 0.0, 1.0],
        },
        merge_result: true,
    })
    else {
        panic!("kept");
    };
    assert!(close(&origin, &[0.0, 0.0, 9e-3]));

    let Feature::Primitive(desc) = migrated(Feature::Primitive(PrimitiveDesc {
        shape: PrimitiveShape::WireArc {
            start: [1.0, 0.0, 0.0],
            via: [0.0, 1.0, 0.0],
            end: [-1.0, 0.0, 0.0],
        },
        frame: PrimitiveFrame {
            origin: [2.0, 2.0, 2.0],
            axis: [0.0, 0.0, 1.0],
            reference: [1.0, 0.0, 0.0],
        },
    })) else {
        panic!("kept");
    };
    assert!(close(&desc.frame.origin, &[2e-3; 3]) && desc.frame.axis == [0.0, 0.0, 1.0]);
    let PrimitiveShape::WireArc { via, .. } = desc.shape else {
        panic!("kept");
    };
    assert!(close(&via, &[0.0, 1e-3, 0.0]));

    let radius = crate::parameter::ParameterId::default();
    let Feature::Fillet { recipe, .. } = migrated(Feature::Fillet {
        edges: vec![],
        radius,
        recipe: crate::feature_blend::FilletRecipeDesc {
            setback: Some(2.0),
            ..Default::default()
        },
    }) else {
        panic!("kept");
    };
    assert!(close(&[recipe.setback.unwrap_or(0.0)], &[2e-3]));
}

/// A raw body snapshot is scaled as a body: a unit cube becomes a
/// millimetre one at the kernel's tolerance.
#[test]
fn a_raw_body_scales_as_a_body() {
    let cube = popkern_core::topology::BRep::unit_cube(Tolerance::default()).expect("cube");
    let Feature::RawBody { snapshot, .. } = migrated(Feature::RawBody {
        snapshot: Box::new(cube),
        origin: crate::feature_snapshot::SnapshotOrigin::Polyhedron,
    }) else {
        panic!("kept");
    };
    let extent = snapshot
        .vertices
        .values()
        .map(|v| {
            v.position
                .x
                .abs()
                .max(v.position.y.abs())
                .max(v.position.z.abs())
        })
        .fold(0.0_f64, f64::max);
    assert!(extent > 0.0 && extent <= 1e-3 * (1.0 + 1e-12), "{extent}");
    snapshot.validate().expect("valid");
}
