//! The size box (FD3): the kernel holds its one resolution within 500 m
//! of the origin, so every operation refuses a body reaching past it, as
//! an operand and as a result, with its own typed error; with the check
//! off (`Mechanism::SizeBox`) the same calls serve.
//!
//! One test: the switch is process-wide.

use std::sync::Arc;

use popkern_bool::{BoolError, BoolOperation, boolean};
use popkern_core::error::{CoreError, ValidationError};
use popkern_core::geometry::{NurbsCurve, Point3, Transform3, Vec3};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::topology::BRep;
use popkern_io::{
    OpaqueBag, RepresentationContext, ShapeRep, ShapeRepKind, StepDocument, StepProductNode,
    UnitContext,
};

fn refused(e: &CoreError) -> bool {
    matches!(
        e,
        CoreError::Validation(ValidationError::OutsideSizeBox { .. })
    )
}

/// A unit cube with its near corner at `x`.
fn cube_at(x: f64) -> BRep {
    BRep::unit_cube()
        .and_then(|c| c.transform(&Transform3::translation(x, 0.0, 0.0)))
        .expect("cube")
}

fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve {
    let at = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![at(a), at(b)],
        weights: vec![1.0, 1.0],
    }
}

/// `body` as a STEP file.
fn step_of(body: &BRep) -> Vec<u8> {
    let doc = StepDocument {
        products: vec![StepProductNode {
            name: "far".into(),
            id: "far".into(),
            children: Vec::new(),
            shapes: vec![Arc::new(ShapeRep {
                kind: ShapeRepKind::AdvancedBrep,
                solids: vec![body.clone()],
                context: RepresentationContext::default(),
                non_brep_items: Vec::new(),
            })],
            metadata: Default::default(),
        }],
        roots: vec![0],
        units: UnitContext::default(),
        opaque_bag: OpaqueBag::default(),
    };
    popkern_io::export_step(&doc, &Default::default()).expect("export")
}

/// Every refusal, by name: whether the call refused as the size box does.
fn calls(far: &BRep) -> Vec<(&'static str, bool)> {
    let edge = far.edges.keys().next().expect("an edge");
    let face = far.faces.keys().next().expect("a face");
    let near = cube_at(498.5);
    let shell = popkern_shell::ShellOptions::default();
    vec![
        (
            "transform, result",
            matches!(
                near.transform(&Transform3::translation(2.0, 0.0, 0.0)),
                Err(ref e) if refused(e)
            ),
        ),
        (
            "ball, result",
            matches!(BRep::sphere(501.0), Err(ref e) if refused(e)),
        ),
        (
            "boolean, operand",
            matches!(
                boolean(BoolOperation::Intersection, far.clone(), near.clone(), None),
                Err(BoolError::CoreError(ref e)) if refused(e)
            ),
        ),
        (
            "strict boolean, operand",
            matches!(
                popkern_bool::boolean_strict(BoolOperation::Subtraction, &near, far, false),
                Err(BoolError::CoreError(ref e)) if refused(e)
            ),
        ),
        (
            "chamfer, operand",
            matches!(
                popkern_blend::chamfer_edges(
                    far,
                    &[popkern_blend::ChamferSpec {
                        edge,
                        kind: popkern_blend::ChamferKind::Equal(0.1),
                    }],
                    &popkern_blend::ChamferOptions::default(),
                    None,
                ),
                Err(popkern_blend::BlendError::Topology(ref e)) if refused(e)
            ),
        ),
        (
            "draft, operand",
            matches!(
                popkern_draft::draft_faces(
                    far,
                    &[popkern_draft::DraftSpec {
                        face,
                        angle: 0.0,
                        pull_direction: Vec3::Z,
                        neutral: popkern_draft::NeutralReference::Plane {
                            origin: Point3::new(0.0, 0.0, 0.0),
                            normal: Vec3::Z,
                        },
                        angle_variation: popkern_draft::AngleVariation::Constant,
                    }],
                    &popkern_draft::DraftOptions::default(),
                    None,
                ),
                Err(popkern_draft::DraftError::Core(ref e)) if refused(e)
            ),
        ),
        (
            "offset, operand",
            matches!(
                popkern_shell::offset::offset_solid(far, -0.1, &shell),
                Err(popkern_shell::ShellError::Core(ref e)) if refused(e)
            ),
        ),
        (
            "offset, result",
            matches!(
                popkern_shell::offset::offset_solid(&near, 0.6, &shell),
                Err(popkern_shell::ShellError::ValidationFailed { ref errors })
                    if matches!(errors[..], [ValidationError::OutsideSizeBox { .. }])
            ),
        ),
        (
            "hole, operand",
            matches!(
                popkern_fastener::holes::clearance_hole(
                    far,
                    &popkern_fastener::ThreadSpec::parse("M6").expect("M6"),
                    Point3::new(500.5, 0.5, 1.0),
                    Vec3::new(0.0, 0.0, -1.0),
                    popkern_fastener::HoleDepth::Blind(0.5),
                    &popkern_fastener::ClearanceHoleOptions::default(),
                ),
                Err(popkern_fastener::FastenerError::Boolean {
                    source: BoolError::CoreError(ref e),
                    ..
                }) if refused(e)
            ),
        ),
        (
            "bolt, result",
            matches!(
                popkern_fastener::builders::hex_bolt(&popkern_fastener::builders::HexBoltParams {
                    spec: popkern_fastener::ThreadSpec::parse("M6").expect("M6"),
                    length: 600.0,
                    thread_length: Some(0.01),
                    across_flats: None,
                    head_height: None,
                    head_chamfer: false,
                    tip_chamfer: false,
                    cosmetic_thread: true,
                }),
                Err(popkern_fastener::FastenerError::Sweep {
                    source: popkern_sweep::SweepError::Core(ref e),
                    ..
                }) if refused(e)
            ),
        ),
        (
            "living hinge, result",
            matches!(
                popkern_hinge::living_hinge(&popkern_hinge::LivingHingeParams::straight(
                    1.0, 1001.0
                )),
                Err(popkern_hinge::HingeError::Validation {
                    source: ValidationError::OutsideSizeBox { .. },
                    ..
                })
            ),
        ),
        (
            "sweep, result",
            matches!(
                popkern_sweep::sweep(
                    &popkern_sweep::SweepProfile::Wire(line([0.0; 3], [0.1, 0.0, 0.0])),
                    &line([0.0; 3], [0.0, 0.0, 501.0]),
                    &popkern_sweep::SweepOptions::default(),
                    None,
                ),
                Err(popkern_sweep::SweepError::Core(ref e)) if refused(e)
            ),
        ),
        (
            "STEP import, result",
            matches!(
                popkern_io::import_step(
                    &step_of(far),
                    &popkern_io::StepImportOptions::default()
                ),
                Err(popkern_io::error::IoError::Validation(ref e)) if refused(e)
            ),
        ),
        (
            "validation",
            matches!(far.validate(), Err(ValidationError::OutsideSizeBox { .. })),
        ),
    ]
}

#[test]
fn every_operation_refuses_a_body_past_the_size_box() {
    // On the box's face is inside.
    let on = cube_at(499.0);
    assert!(on.outside_size_box().is_none());
    assert!(on.validate().is_ok());

    let far = with_disabled(&[Mechanism::SizeBox], || cube_at(500.0));
    let extent = far.outside_size_box().expect("past the box");
    assert_eq!((extent.min.x, extent.max.x), (500.0, 501.0));

    let served: Vec<_> = calls(&far).into_iter().filter(|(_, r)| !r).collect();
    assert!(served.is_empty(), "not refused: {served:?}");

    let refused: Vec<_> = with_disabled(&[Mechanism::SizeBox], || calls(&far))
        .into_iter()
        .filter(|(_, r)| *r)
        .collect();
    assert!(
        refused.is_empty(),
        "refused with the check off: {refused:?}"
    );
}
