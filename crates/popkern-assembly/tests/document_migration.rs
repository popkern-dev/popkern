//! Assemblies saved before the kernel held metres (format version 5,
//! no unit) open in metres (PK-1423, migrate on load): placements, mate
//! places and distances, length parameters and a distance drive scale by
//! 1e-3, the assembly takes the millimetre unit, and each part tree
//! migrates by its own rule.

use popkern_assembly::{
    Assembly, Datum, Document, Mate, MateDrive, MateEntity, MateKind, MateRef, Parent, Placement,
};
use popkern_history::unit::Unit;
use popkern_script::Plane;
use popkern_script::prelude::*;

fn block() -> Model {
    let mut m = Model::new().unit(Unit::Meters); // raw numbers, as a version-5 part held
    m.profile(Plane::XY)
        .rect(10.0, 5.0)
        .sketch("block")
        .expect("sketch")
        .extrude(&mut m, End::Blind(2.0.into()))
        .expect("extrude");
    m
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-15 * b.abs().max(1e-3)
}

/// The bytes a version-5 writer would have saved for this assembly:
/// raw numbers, no unit, a driven distance mate on a literal axis.
fn version_5_bytes() -> Vec<u8> {
    let mut asm = Assembly::new("old");
    let d = asm.add_part("block", block()).expect("part");
    asm.place(Parent::Root, d, Some("base"), Placement::identity())
        .expect("base");
    asm.place(
        Parent::Root,
        d,
        Some("moving"),
        Placement::translation(20.0, 0.0, 4.0),
    )
    .expect("moving");
    let bytes = asm.to_pkn_bytes().expect("save");
    let mut json: serde_json::Value = serde_json::from_slice(&bytes).expect("json");
    json["version"] = 5.into();
    let body = &mut json["assembly"];
    body.as_object_mut().expect("object").remove("length_unit");
    // The version-5 writer's default-unit part: its numbers as written,
    // no unit and no build tolerance of its own.
    for definition in body["definitions"].as_array_mut().expect("definitions") {
        if let Some(tree) = definition.get_mut("part").and_then(|t| t.as_object_mut()) {
            tree.remove("build_tolerance");
            tree.remove("length_unit");
        }
    }
    let mate = Mate {
        kind: MateKind::Distance {
            distance: 4.0,
            aligned: true,
        },
        a: MateRef {
            instance: "base".into(),
            entity: MateEntity::Plane {
                origin: [0.0, 0.0, 2.0],
                normal: [0.0, 0.0, 1.0],
            },
        },
        b: MateRef {
            instance: "moving".into(),
            entity: MateEntity::Datum { datum: Datum::Xy },
        },
        drive: Some(MateDrive {
            param: "gap".into(),
            scale: 1.0,
            offset: 1.0,
        }),
    };
    body["mates"] = serde_json::json!([serde_json::to_value(&mate).expect("mate")]);
    body["params"] = serde_json::json!([{
        "name": "gap", "value": 3.0, "unit": serde_json::to_value(Unit::Meters).expect("unit"),
        "bounds": [0.0, 10.0]
    }]);
    serde_json::to_vec(&json).expect("bytes")
}

#[test]
fn a_version_5_assembly_opens_in_metres() {
    let Document::Assembly(asm) = Document::from_pkn_bytes(&version_5_bytes()).expect("open")
    else {
        panic!("an assembly");
    };
    assert_eq!(asm.length_unit(), Some(Unit::Millimeters));
    let moving = asm
        .leaves()
        .into_iter()
        .find(|r| r.path.to_string() == "moving")
        .expect("moving")
        .world
        .origin();
    assert!(
        close(moving.x, 0.02) && close(moving.z, 0.004),
        "{moving:?}"
    );

    let mate = &asm.mates()[0];
    let MateKind::Distance { distance, .. } = mate.kind else {
        panic!("distance kept");
    };
    assert!(close(distance, 0.004));
    let MateEntity::Plane { origin, normal } = mate.a.entity else {
        panic!("plane kept");
    };
    assert!(close(origin[2], 0.002) && normal == [0.0, 0.0, 1.0]);

    // gap: 3 raw (metre-tagged) is 3 mm now, shown as 3 within [0, 10].
    let gap = &asm.params()[0];
    assert_eq!(gap.unit, Unit::Millimeters);
    assert!(close(gap.value, 0.003) && close(gap.display_value(), 3.0));
    assert_eq!(gap.bounds, Some([0.0, 10.0]));
    // distance = offset + scale × gap holds in metres: 1 mm + 3 mm.
    let drive = mate.drive.as_ref().expect("driven");
    assert!(close(drive.value(gap.value), 0.004), "{drive:?}");
}

#[test]
fn a_version_5_assembly_part_tree_migrates_with_it() {
    let Document::Assembly(mut asm) = Document::from_pkn_bytes(&version_5_bytes()).expect("open")
    else {
        panic!("an assembly");
    };
    let parts = asm.part_models_mut();
    let (_, model) = parts.into_iter().next().expect("a part");
    assert_eq!(
        model
            .tree()
            .last_report()
            .length_migration
            .map(|m| m.from_version),
        Some(5)
    );
    model.replay().expect("replay");
    let body = model.tree().current_brep().expect("body");
    let span = |axis: usize| {
        let c =
            |v: &popkern_core::topology::Vertex| [v.position.x, v.position.y, v.position.z][axis];
        let (lo, hi) = body
            .vertices
            .values()
            .fold((f64::MAX, f64::MIN), |(lo, hi), v| {
                (lo.min(c(v)), hi.max(c(v)))
            });
        hi - lo
    };
    let spans = [span(0), span(1), span(2)];
    assert!(
        close(spans[0], 0.01) && close(spans[1], 0.005) && close(spans[2], 0.002),
        "10 x 5 x 2 mm: {spans:?}"
    );
}

#[test]
fn a_saved_assembly_opens_unchanged() {
    let Document::Assembly(asm) = Document::from_pkn_bytes(&version_5_bytes()).expect("open")
    else {
        panic!("an assembly");
    };
    let bytes = asm.to_pkn_bytes().expect("save");
    let Document::Assembly(again) = Document::from_pkn_bytes(&bytes).expect("open") else {
        panic!("an assembly");
    };
    assert_eq!(again.mates(), asm.mates());
    assert_eq!(again.params(), asm.params());
    assert_eq!(again.length_unit(), asm.length_unit());
}
