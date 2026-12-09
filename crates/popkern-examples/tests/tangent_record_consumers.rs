//! General bodies with tangent-record topology through every consumer
//! (tangency design §4.8 item 8, W3.8): a rod lying along a box's top
//! (a line contact, the tangent curve imprinted in both faces), a ball
//! seated in a bore of its own radius (a circle contact round its
//! equator) and a ball resting on a box (a point contact, a vertex loop
//! on the box's face), each the union under `NonManifoldPolicy::General`.
//! Each consumer carries the body: validation, the general mesher (each
//! solid region's triangles enclose its volume), the region measures,
//! STEP both ways (re-read as the same general body, and as its pieces
//! under the default option), and a boolean taking it as an operand.

use std::f64::consts::PI;
use std::sync::Arc;

use popkern_bool::{BoolOperation, BoolOptions, NonManifoldPolicy, boolean_with_options};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};
use popkern_io::{
    OpaqueBag, ProductMetadata, RepresentationContext, ShapeRep, ShapeRepKind, StepDocument,
    StepExportOptions, StepImportOptions, StepNonManifold, StepProductNode, UnitContext,
    export_step, import_step,
};

const GENERAL: BoolOptions = BoolOptions {
    non_manifold: NonManifoldPolicy::General,
};

fn block(lo: (f64, f64, f64), hi: (f64, f64, f64), tol: Tolerance) -> BRep {
    let rect = |z: f64| {
        vec![
            Point3::new(lo.0, lo.1, z),
            Point3::new(hi.0, lo.1, z),
            Point3::new(hi.0, hi.1, z),
            Point3::new(lo.0, hi.1, z),
        ]
    };
    BRep::polygon_frustum(&rect(lo.2), &rect(hi.2), tol).expect("block")
}

fn ball(r: f64, c: (f64, f64, f64), tol: Tolerance) -> BRep {
    BRep::sphere(r, tol)
        .and_then(|b| b.transform(&Transform3::translation(c.0, c.1, c.2)))
        .expect("ball")
}

/// A cylinder of radius `r`, `length` long from `base`, along x when
/// `along_x`, else along z.
fn rod(base: Point3, along_x: bool, r: f64, length: f64, tol: Tolerance) -> BRep {
    let mut body = BRep::cylinder(r, length, tol).expect("rod");
    if along_x {
        body = body
            .transform(&Transform3::rotation_y(0.5 * PI))
            .expect("turns");
    }
    body.transform(&Transform3::translation(base.x, base.y, base.z))
        .expect("places")
}

/// A tangent-record case: its name, the general union and the volumes
/// of its solid regions, sorted.
struct Case {
    name: &'static str,
    body: BRep,
    volumes: Vec<f64>,
}

fn cases() -> Vec<Case> {
    let tol = Tolerance::default();
    let union = |a: BRep, b: BRep| {
        boolean_with_options(BoolOperation::Union, a, b, tol, None, &GENERAL)
            .expect("the general union serves")
    };
    let slab = || block((-5.0, -5.0, -2.0), (5.0, 5.0, 0.0), tol);
    let sorted = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        v
    };
    let bored = boolean_with_options(
        BoolOperation::Subtraction,
        slab(),
        rod(Point3::new(0.0, 0.0, -3.0), false, 1.0, 4.0, tol),
        tol,
        None,
        &GENERAL,
    )
    .expect("the bore");
    vec![
        Case {
            name: "rod lying on a slab",
            body: union(
                slab(),
                rod(Point3::new(-3.0, 0.0, 1.0), true, 1.0, 6.0, tol),
            ),
            volumes: sorted(vec![200.0, 6.0 * PI]),
        },
        Case {
            name: "ball seated in a bore",
            body: union(bored, ball(1.0, (0.0, 0.0, -1.0), tol)),
            volumes: sorted(vec![200.0 - 2.0 * PI, 4.0 / 3.0 * PI]),
        },
        Case {
            name: "ball resting on a slab",
            body: union(slab(), ball(1.0, (0.0, 0.0, 1.0), tol)),
            volumes: sorted(vec![200.0, 4.0 / 3.0 * PI]),
        },
    ]
}

fn region_volumes(body: &BRep) -> Vec<f64> {
    let mut v: Vec<f64> = popkern_measure::region_volumes(body, &body.tolerance)
        .expect("volumes")
        .into_iter()
        .map(|(_, v)| v)
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

fn assert_volumes(what: &str, got: &[f64], want: &[f64], rel: f64) {
    assert_eq!(got.len(), want.len(), "{what}: {got:?} for {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < rel * w, "{what}: {got:?} for {want:?}");
    }
}

/// The union is one general body holding its contact, valid, each solid
/// region the volume of its operand.
#[test]
fn validation_and_measures_carry_tangent_records() {
    for case in cases() {
        let body = &case.body;
        assert_eq!(body.body_kind(), BodyKind::General, "{}", case.name);
        assert!(!body.contacts().is_empty(), "{}: contact held", case.name);
        let errors = body.validate_all();
        assert!(errors.is_empty(), "{}: {errors:?}", case.name);
        assert_volumes(case.name, &region_volumes(body), &case.volumes, 1e-6);
    }
}

/// The general mesher meshes every face, and each solid region's
/// triangles, faced out of it, enclose its volume.
#[test]
fn the_general_mesh_encloses_each_region() {
    for case in cases() {
        let body = &case.body;
        let mesh =
            popkern_mesh::tessellate_general(body, &popkern_mesh::TessellationOptions::default())
                .unwrap_or_else(|e| panic!("{}: {e}", case.name));
        let mut meshed: Vec<f64> = popkern_measure::region_volumes(body, &body.tolerance)
            .expect("volumes")
            .into_iter()
            .map(|(region, _)| {
                let p = |i: usize| mesh.mesh.vertices[i].position;
                mesh.region_triangles(region)
                    .iter()
                    .map(|&(t, flip)| {
                        let tri = mesh.mesh.triangles[t];
                        let (a, b, c) = (p(tri[0]), p(tri[1]), p(tri[2]));
                        let v = Vec3::new(a.x, a.y, a.z)
                            .dot(&Vec3::new(b.x, b.y, b.z).cross(&Vec3::new(c.x, c.y, c.z)))
                            / 6.0;
                        if flip { -v } else { v }
                    })
                    .sum::<f64>()
            })
            .collect();
        meshed.sort_by(f64::total_cmp);
        // Facets inside a curved face cut its chord: a percent at the
        // default chord height.
        assert_volumes(case.name, &meshed, &case.volumes, 1e-2);
    }
}

fn document(body: &BRep) -> StepDocument {
    StepDocument {
        products: vec![StepProductNode {
            name: "contact".into(),
            id: "contact".into(),
            children: vec![],
            shapes: vec![Arc::new(ShapeRep {
                kind: ShapeRepKind::AdvancedBrep,
                solids: vec![body.clone()],
                context: RepresentationContext::default(),
                non_brep_items: vec![],
            })],
            metadata: ProductMetadata::default(),
        }],
        roots: vec![0],
        units: UnitContext::default(),
        opaque_bag: OpaqueBag::default(),
    }
}

fn bodies_of(bytes: &[u8], non_manifold: StepNonManifold) -> Vec<BRep> {
    import_step(
        bytes,
        &StepImportOptions {
            non_manifold,
            ..Default::default()
        },
    )
    .expect("import")
    .document
    .products
    .iter()
    .flat_map(|p| p.shapes.iter().flat_map(|s| s.solids.iter().cloned()))
    .collect()
}

/// STEP writes the general body and reads it back as the same general
/// body under the general option, and as its manifold pieces, each
/// valid, under the default one.
#[test]
fn step_round_trips_tangent_records() {
    for case in cases() {
        let bytes = export_step(&document(&case.body), &StepExportOptions::default())
            .unwrap_or_else(|e| panic!("{}: export {e}", case.name));
        let again = bodies_of(&bytes, StepNonManifold::General);
        assert_eq!(again.len(), 1, "{}: one body", case.name);
        let back = &again[0];
        assert_eq!(back.body_kind(), BodyKind::General, "{}", case.name);
        let errors = back.validate_all();
        assert!(errors.is_empty(), "{}: re-read {errors:?}", case.name);
        assert_volumes(case.name, &region_volumes(back), &case.volumes, 1e-6);
        let pieces = bodies_of(&bytes, StepNonManifold::default());
        assert_eq!(pieces.len(), case.volumes.len(), "{}: pieces", case.name);
        for piece in &pieces {
            let errors = piece.validate_all();
            assert!(errors.is_empty(), "{}: piece {errors:?}", case.name);
        }
    }
}

/// A boolean takes the general body as an operand: a block away from
/// the contact unites with it, the contact kept.
#[test]
fn a_boolean_takes_a_tangent_record_body_as_an_operand() {
    let tol = Tolerance::default();
    for case in cases() {
        let far = block((-5.0, -5.0, -4.0), (5.0, 5.0, -3.0), tol);
        let united = boolean_with_options(
            BoolOperation::Union,
            case.body.clone(),
            far,
            tol,
            None,
            &GENERAL,
        )
        .unwrap_or_else(|e| panic!("{}: {e}", case.name));
        assert_eq!(united.body_kind(), BodyKind::General, "{}", case.name);
        assert!(!united.contacts().is_empty(), "{}: contact kept", case.name);
        let errors = united.validate_all();
        assert!(errors.is_empty(), "{}: {errors:?}", case.name);
        let mut want = case.volumes.clone();
        want.push(100.0);
        want.sort_by(f64::total_cmp);
        assert_volumes(case.name, &region_volumes(&united), &want, 1e-6);
    }
}
