// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].

use popkern_core::naming::{EntityName, EntityRole, OperationId, RoleCategory};

use crate::FeatureTree;
use crate::feature::{ExtrudeEnd, Feature, OperationMode, SketchPlaneDesc};
use crate::parameter::ParameterId;
use crate::unit::Unit;

/// Build an `EntityName` referencing the generated face at `op_id`.
fn face_name(op_id: u64) -> EntityName {
    EntityName {
        operation: OperationId(op_id),
        role: EntityRole {
            category: RoleCategory::Generated,
            index: 0,
        },
        ancestors: Vec::new(),
    }
}

fn add_param(tree: &mut FeatureTree, name: &str, value: f64, unit: Unit) -> ParameterId {
    tree.parameters_mut()
        .add_global(name, value, unit)
        .expect("add param")
}

// ---------------------------------------------------------------------------
// Test 7: Round-trip for all feature types
// ---------------------------------------------------------------------------

#[test]
fn save_load_all_feature_types() {
    use crate::feature::{AxisDesc, BoolOpKind, RevolveEnd, ShellDirectionKind, Vec3Desc};
    use crate::node::BodyId;

    let mut tree = FeatureTree::new();
    tree.add_feature(
        Feature::Sketch {
            plane: SketchPlaneDesc::XY,
            sketch_data: crate::SketchPayload::Constraint("base".into()),
        },
        "Sketch",
    );

    let dist = add_param(&mut tree, "_d", 10.0, Unit::Meters);
    tree.add_feature(
        Feature::Extrude {
            face: face_name(1),
            direction: Some(Vec3Desc::Literal([0.0, 0.0, 1.0])),
            end_condition: ExtrudeEnd::Blind { distance: dist },
            mode: OperationMode::NewBody,
            draft_angle: None,
            second_direction: None,
        },
        "Extrude",
    );

    let r = add_param(&mut tree, "_r", 2.0, Unit::Millimeters);
    tree.add_feature(
        Feature::Fillet {
            edges: vec![face_name(2)],
            radius: r,
            recipe: Default::default(),
        },
        "Fillet",
    );

    let cd = add_param(&mut tree, "_cd", 1.5, Unit::Millimeters);
    tree.add_feature(
        Feature::Chamfer {
            edges: vec![face_name(2)],
            distance: cd,
            kind: Default::default(),
            corner: crate::feature_blend::ChamferCornerDesc::Apex,
        },
        "Chamfer",
    );

    let st = add_param(&mut tree, "_st", 0.5, Unit::Millimeters);
    tree.add_feature(
        Feature::Shell {
            faces_to_remove: vec![face_name(2)],
            thickness: st,
            direction: ShellDirectionKind::Outward,
            join_style: crate::feature::JoinStyleKind::Intersection,
            trim_policy: crate::feature::TrimPolicyKind::Decline,
        },
        "Shell",
    );

    let tt = add_param(&mut tree, "_tt", 0.2, Unit::Millimeters);
    tree.add_feature(
        Feature::Thicken {
            thickness: tt,
            join_style: crate::feature::JoinStyleKind::default(),
            trim_policy: crate::feature::TrimPolicyKind::default(),
            side: crate::feature::ThickenSideKind::default(),
        },
        "Thicken",
    );
    let od = add_param(&mut tree, "_od", 0.1, Unit::Millimeters);
    tree.add_feature(
        Feature::OffsetSolid {
            distance: od,
            join_style: crate::feature::JoinStyleKind::default(),
            trim_policy: crate::feature::TrimPolicyKind::default(),
        },
        "OffsetSolid",
    );

    let da = add_param(&mut tree, "_da", 0.1, Unit::Radians);
    tree.add_feature(
        Feature::Draft {
            faces: vec![face_name(2)],
            angle: da,
            neutral_plane: crate::NeutralPlaneDesc::Face(face_name(2)),
        },
        "Draft",
    );

    tree.add_feature(
        Feature::Boolean {
            operation: BoolOpKind::Subtraction,
            tool_body: BodyId(1),
            non_manifold: Default::default(),
            fit: Default::default(),
        },
        "Boolean",
    );

    let ra = add_param(&mut tree, "_ra", 3.5, Unit::Radians);
    tree.add_feature(
        Feature::Revolve {
            face: face_name(2),
            axis: AxisDesc::Literal {
                origin: [0.0; 3],
                direction: [0.0, 1.0, 0.0],
            },
            end_condition: RevolveEnd::Blind { angle: ra },
            mode: OperationMode::Boss,
        },
        "Revolve",
    );

    let tw = add_param(&mut tree, "_tw", 0.0, Unit::Radians);
    tree.add_feature(
        Feature::Sweep {
            face: face_name(2),
            path_edge: face_name(2),
            twist: tw,
            mode: OperationMode::Cut,
            path: None,
        },
        "Sweep",
    );

    tree.add_feature(
        Feature::Loft {
            sections: vec![face_name(2), face_name(3)],
            closed: true,
            mode: OperationMode::NewBody,
        },
        "Loft",
    );

    let pr = add_param(&mut tree, "_pr", 3.0, Unit::Millimeters);
    tree.add_feature(
        Feature::Pipe {
            path_edge: face_name(2),
            radius: pr,
            mode: OperationMode::NewBody,
        },
        "Pipe",
    );

    // The analytic sketch dialect (PK-364), with one bound dimension.
    let radius = add_param(&mut tree, "_radius", 0.25, Unit::Meters);
    tree.add_feature(
        Feature::Sketch {
            plane: SketchPlaneDesc::XY,
            sketch_data: crate::SketchPayload::Analytic(popkern_sketch::AnalyticProfile {
                shape: popkern_sketch::ProfileShape::Circle {
                    radius: radius.into(),
                },
                center: [1.0.into(), 0.0.into()],
            }),
        },
        "AnalyticSketch",
    );

    let bytes = tree.save().expect("save all features");
    let loaded = FeatureTree::load(&bytes).expect("load all features");

    assert_eq!(loaded.timeline().len(), tree.timeline().len());
    let labels = [
        "Sketch",
        "Extrude",
        "Fillet",
        "Chamfer",
        "Shell",
        "Thicken",
        "OffsetSolid",
        "Draft",
        "Boolean",
        "Revolve",
        "Sweep",
        "Loft",
        "Pipe",
        "AnalyticSketch",
    ];
    for (i, &fid) in loaded.timeline().iter().enumerate() {
        assert_eq!(loaded.feature(fid).unwrap().label, labels[i]);
    }
    let ids = loaded.timeline().to_vec();
    let f = |i: usize| &loaded.feature(ids[i]).unwrap().feature;
    assert!(matches!(f(2), Feature::Fillet { .. }));
    assert!(matches!(f(4), Feature::Shell { .. }));
    assert!(matches!(
        f(5),
        Feature::Thicken {
            join_style: crate::feature::JoinStyleKind::Arc,
            ..
        }
    ));
    assert!(matches!(f(6), Feature::OffsetSolid { .. }));
    // The Shell variant's knobs survive the round trip.
    assert!(matches!(
        f(4),
        Feature::Shell {
            join_style: crate::feature::JoinStyleKind::Intersection,
            trim_policy: crate::feature::TrimPolicyKind::Decline,
            ..
        }
    ));
    assert!(matches!(f(8), Feature::Boolean { .. }));
    assert!(matches!(f(9), Feature::Revolve { .. }));
    assert!(matches!(f(11), Feature::Loft { .. }));
    assert!(matches!(f(12), Feature::Pipe { .. }));
    // The analytic arm survives with its binding intact; the constraint
    // arm stays the bare string (v3 wire form).
    match f(13) {
        Feature::Sketch {
            sketch_data: crate::SketchPayload::Analytic(profile),
            ..
        } => {
            assert_eq!(
                profile.shape,
                popkern_sketch::ProfileShape::Circle {
                    radius: crate::ScalarBinding::Parameter(radius)
                }
            );
            assert_eq!(profile.center, [1.0.into(), 0.0.into()]);
        }
        other => panic!("expected analytic sketch, got {other:?}"),
    }
    assert!(matches!(
        f(0),
        Feature::Sketch {
            sketch_data: crate::SketchPayload::Constraint(_),
            ..
        }
    ));
}

// ---------------------------------------------------------------------------
// Test 8: Suppressed + config state round-trip
// ---------------------------------------------------------------------------

#[test]
fn save_load_preserves_suppressed_and_config() {
    let mut tree = FeatureTree::new();
    let s0 = tree.add_feature(
        Feature::Sketch {
            plane: SketchPlaneDesc::XY,
            sketch_data: crate::SketchPayload::Constraint(String::new()),
        },
        "S0",
    );
    let _s1 = tree.add_feature(
        Feature::Sketch {
            plane: SketchPlaneDesc::XZ,
            sketch_data: crate::SketchPayload::Constraint(String::new()),
        },
        "S1",
    );
    tree.suppress(s0);

    let cfg_id = tree.add_config("Big", "big").expect("add config");
    let pid = tree
        .add_global_parameter("width", 5.0, Unit::Meters)
        .expect("param");
    tree.set_config_override(cfg_id, pid, crate::config::ParamOverride::Literal(20.0))
        .expect("override");
    tree.set_active_config(Some(cfg_id));

    let bytes = tree.save().expect("save");
    let loaded = FeatureTree::load(&bytes).expect("load");

    let ids = loaded.timeline().to_vec();
    assert!(loaded.feature(ids[0]).unwrap().suppressed);
    assert!(!loaded.feature(ids[1]).unwrap().suppressed);
    assert_eq!(loaded.configs().len(), 1);
    let cfg = loaded.config(loaded.configs()[0]).unwrap();
    assert_eq!(cfg.name, "Big");
    assert_eq!(
        loaded.config_overrides(loaded.configs()[0]).unwrap().len(),
        1
    );
    assert!(loaded.active_config().is_some());
}

#[test]
fn a_boolean_saves_its_non_manifold_policy_only_when_not_the_default() {
    use crate::feature::{BoolOpKind, NonManifoldPolicy};
    use crate::node::BodyId;
    let feature = |non_manifold| Feature::Boolean {
        operation: BoolOpKind::Union,
        tool_body: BodyId(1),
        non_manifold,
        fit: Default::default(),
    };
    let declined = serde_json::to_string(&feature(NonManifoldPolicy::Decline)).expect("save");
    assert!(!declined.contains("non_manifold"), "{declined}");
    let split = feature(NonManifoldPolicy::SplitToManifold);
    let saved = serde_json::to_string(&split).expect("save");
    assert!(saved.contains("SplitToManifold"), "{saved}");
    let loaded: Feature = serde_json::from_str(&saved).expect("load");
    assert_eq!(serde_json::to_string(&loaded).expect("save"), saved);
    // A document saved before the policy existed loads as the default.
    let old: Feature = serde_json::from_str(&declined).expect("load old");
    assert!(matches!(
        old,
        Feature::Boolean {
            non_manifold: NonManifoldPolicy::Decline,
            ..
        }
    ));
}

/// A looser fit is saved, and left out when it is the default, as it is in
/// every document from before there was one.
#[test]
fn a_boolean_saves_its_fit_only_when_not_the_default() {
    use crate::feature::{BoolOpKind, Fit, NonManifoldPolicy};
    let feature = |fit| Feature::Boolean {
        operation: BoolOpKind::Union,
        tool_body: crate::node::BodyId(1),
        non_manifold: NonManifoldPolicy::Decline,
        fit,
    };
    let old = serde_json::to_string(&feature(Fit::Resolution)).expect("save");
    assert!(!old.contains("fit"), "{old}");
    let read = |s: &str| serde_json::from_str::<Feature>(s).expect("load");
    let fit = |f: Feature| match f {
        Feature::Boolean { fit, .. } => fit,
        other => panic!("{other:?}"),
    };
    assert_eq!(fit(read(&old)), Fit::Resolution);
    let loose = serde_json::to_string(&feature(Fit::Within(5e-6))).expect("save");
    assert_eq!(fit(read(&loose)), Fit::Within(5e-6));
}

/// A thicken's side is written only when it is not both (so a two-sided
/// thicken's document is what it was before sides existed), a document
/// without one reads as both, and a sided one round-trips; a face
/// removal round-trips its names.
#[test]
fn a_thicken_side_is_written_only_when_one_sided() {
    use crate::feature::ThickenSideKind;
    let mut tree = FeatureTree::new();
    let t = add_param(&mut tree, "_t", 1.0, Unit::Millimeters);
    let thicken = |side| Feature::Thicken {
        thickness: t,
        join_style: crate::feature::JoinStyleKind::default(),
        trim_policy: crate::feature::TrimPolicyKind::default(),
        side,
    };
    let both = serde_json::to_value(thicken(ThickenSideKind::Both)).expect("json");
    assert!(
        both.get("Thicken").and_then(|v| v.get("side")).is_none(),
        "{both}"
    );
    let back: Feature = serde_json::from_value(both).expect("reads");
    assert_eq!(
        serde_json::to_value(back).expect("json"),
        serde_json::to_value(thicken(ThickenSideKind::Both)).expect("json")
    );
    let outward = serde_json::to_value(thicken(ThickenSideKind::Outward)).expect("json");
    assert_eq!(outward["Thicken"]["side"], "Outward", "{outward}");
    let back: Feature = serde_json::from_value(outward).expect("reads");
    assert!(matches!(
        back,
        Feature::Thicken {
            side: ThickenSideKind::Outward,
            ..
        }
    ));
    let removal = Feature::RemoveFaces {
        faces: vec![face_name(2), face_name(3)],
    };
    let back: Feature =
        serde_json::from_value(serde_json::to_value(&removal).expect("json")).expect("reads");
    assert!(matches!(back, Feature::RemoveFaces { ref faces } if faces.len() == 2));
}
