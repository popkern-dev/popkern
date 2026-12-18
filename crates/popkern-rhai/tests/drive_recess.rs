//! Screw drive recesses from scripts (PK-1414): placed by an axis or a
//! face, on surfaces of every kind, at true scale in any unit, replayed,
//! emitted and refused.

use popkern_rhai::{ScriptHost, to_rhai};

fn run(script: &str) -> popkern_rhai::RunOutcome {
    ScriptHost::new()
        .run(script, "drive_recess.rhai")
        .unwrap_or_else(|e| panic!("{e}\n{script}"))
}

fn error(script: &str) -> String {
    match ScriptHost::new().run(script, "drive_recess.rhai") {
        Ok(_) => panic!("must fail:\n{script}"),
        Err(e) => e.to_string(),
    }
}

fn volume(outcome: popkern_rhai::RunOutcome) -> f64 {
    let part = outcome.model.expect("model").to_part().expect("part");
    popkern_measure::body_volume(part.brep(), &part.tolerance()).expect("volume")
}

/// What `recess` takes out of the body `b` that `body` makes, in mm³
/// (the scripts are in millimetres; the kernel holds metres).
fn removed(body: &str, recess: &str) -> f64 {
    let whole = volume(run(&format!("let m = model();\n{body}\nm")));
    let cut = volume(run(&format!(
        "let m = model();\n{body}\nb = b.{recess};\nm.assert_watertight();\nm"
    )));
    (whole - cut) * 1e9
}

/// A wavy free-form top, a spline wall, a bore, a ring's outside and a
/// cone each take a lobed, a pointed and a flat-walled drive. A point on
/// the face places it. The wall's seam runs through its recess.
#[test]
fn drives_go_into_every_kind_of_surface() {
    let wavy = r#"
let net = [];
for i in 0..6 {
    let row = [];
    for j in 0..6 { row.push([i*10.0 - 5.0, j*10.0 - 5.0, 20.0 + 3.0*sin(i*1.1 + 0.3)*cos(j*0.9)]); }
    net.push(row);
}
let top = m.tool(|m| m.sheet_nurbs(net, #{ degree: 3 }));
let b = m.box(40.0, 40.0, 40.0).split([top], containing([20.0, 20.0, 2.0]))[0];"#;
    let spline = r#"
let b = m.profile(xy()).spline([[20.0,0.0],[14.0,14.0],[0.0,17.0],[-15.0,12.0],[-19.0,0.0],[-12.0,-15.0],[0.0,-18.0],[15.0,-13.0]]).sketch("s").extrude(blind(30.0));"#;
    let bore = "let b = m.box(60.0, 60.0, 40.0).subtract(m.tool(|m| m.cylinder(15.0, 60.0, #{ at: [30.0, 30.0, -10.0] })));";
    let hosts = [
        (wavy, "nurbs", "[21.0, 19.0, 24.0]"),
        (spline, "nurbs", "[13.0, 13.0, 15.0]"),
        (bore, "cylinder", "[30.0, 45.0, 20.0]"),
        ("let b = m.torus(30.0, 10.0);", "torus", "[28.0, 28.0, 2.0]"),
        (
            "let b = m.cone(15.0, 5.0, 30.0);",
            "cone",
            "[0.0, 10.0, 15.0]",
        ),
    ];
    // What each takes out of a flat face.
    let drives = [("T25", 25.38733), ("PH2", 12.36732), ("SL5.5", 8.8)];
    for (body, kind, at) in hosts {
        for (drive, flat) in drives {
            let got = removed(
                body,
                &format!(r#"drive_recess(faces().kind("{kind}"), "{drive}", #{{ at: {at} }})"#),
            );
            assert!(
                got > 0.9 * flat && got < 1.1 * flat,
                "{drive} in {kind}: {got} for {flat} on the flat\n{body}"
            );
        }
    }
}

/// A T25 is 4.5 mm across in a model of any length unit.
#[test]
fn designations_are_true_millimetres_in_every_unit() {
    for (unit, per_mm) in [("mm", 1.0), ("cm", 0.1), ("in", 1.0 / 25.4)] {
        let side = 20.0 * per_mm;
        let model = run(&format!(
            r#"
let m = model(#{{ unit: "{unit}" }});
let b = m.box({side}, {side}, {side});
b = b.drive_recess(faces().facing("z").at_height({side}), "T25", #{{ label: "drive" }});
m.assert_watertight();
m"#
        ));
        let cut = volume(model);
        let whole = (20.0e-3_f64).powi(3);
        let taken = (whole - cut) * 1e9;
        assert!((taken - 25.38733).abs() < 2e-3, "{unit}: {taken} mm3");
    }
}

/// The recorded size is a parameter: changed, the recess follows, still
/// in the middle of its face when the body changes too.
#[test]
fn a_recess_follows_its_size_and_its_face() {
    let script = |side: f64, across: f64| {
        format!(
            r#"
let m = model(#{{ unit: "m" }});
m.param("side", 20.0, "m");
m.param("across", 4.0, "m");
let b = m.box(p("side"), p("side"), 10.0);
b = b.drive_recess(faces().facing("z").at_height(10.0), #{{ style: "hex", size: p("across") }}, #{{ depth: 2.0 }});
m.set_param("side", {side:?});
m.set_param("across", {across:?});
m.assert_watertight();
m"#
        )
    };
    for (side, across) in [(20.0, 4.0), (30.0, 6.0)] {
        let mut model = run(&script(side, across)).model.expect("model");
        let part = model.to_part().expect("part");
        let volume = popkern_measure::body_volume(part.brep(), &part.tolerance()).expect("volume");
        let hex = 3.0_f64.sqrt() / 2.0 * across * across;
        assert!((volume - (side * side * 10.0 - 2.0 * hex)).abs() < 1e-6);
        let floor: Vec<_> = part
            .brep()
            .vertices
            .iter()
            .map(|(_, v)| v.position)
            .filter(|p| (p.z - 8.0).abs() < 1e-9)
            .collect();
        assert_eq!(floor.len(), 6);
        let middle = floor.iter().map(|p| p.x).sum::<f64>() / 6.0;
        assert!((middle - side / 2.0).abs() < 1e-9, "centred: {middle}");
    }
}

/// Every option and both placements come back from the emitted script as
/// the same body.
#[test]
fn recesses_emit_back_to_script() {
    let outcome = run(r#"
let m = model();
let b = m.box(40.0, 40.0, 10.0);
b = b.drive_recess(axis_at([10.0, 10.0, 10.0], [0.0, 0.0, -1.0]), "TR25", #{ depth: 3.0, clearance: 0.1, angle: 12.0, label: "torx" });
b = b.drive_recess(faces().facing("z").at_height(10.0), #{ style: "torq_set", size: 5.0, width: 1.0 }, #{ at: [30.0, 28.0, 10.0], label: "set" });
m.assert_watertight();
m"#);
    let mut model = outcome.model.expect("model");
    let emitted = to_rhai(&mut model).expect("emit");
    for part in [
        r#"style: "torx", size: 4.5, pin: true"#,
        r#"style: "torq_set", size: 5.0, width: 1.0"#,
        "clearance: 0.1",
        "angle: 12",
        "at: [30",
    ] {
        assert!(emitted.contains(part), "'{part}' in:\n{emitted}");
    }
    assert!(!emitted.contains("clearance: 0.0"), "{emitted}");
    let part = model.to_part().expect("part");
    let first = popkern_measure::body_volume(part.brep(), &part.tolerance()).expect("volume");
    assert!((volume(run(&emitted)) - first).abs() <= 1e-12 * first);
}

/// The faces and edges a recess leaves keep their names, so the next
/// feature finds them, and its own can be picked too.
#[test]
fn later_features_find_their_faces_and_edges() {
    run(r#"
let m = model();
let b = m.box(40.0, 40.0, 10.0);
b = b.drive_recess(axis_at([12.0, 12.0, 10.0], [0.0, 0.0, -1.0]), "T25", #{ label: "a" });
b = b.drive_recess(faces().facing("z").at_height(10.0), "PH2", #{ at: [28.0, 28.0, 10.0], label: "b" });
b = b.fillet(edges().at_height(10.0).direction("x").straight().chord_length_between(39.0, 41.0), 1.0);
b = b.drive_recess(axis_at([28.0, 12.0, 10.0], [0.0, 0.0, -1.0]), "H5", #{ label: "c" });
b = b.chamfer(edges().at_height(7.0).straight(), 0.2);
m.assert_watertight();
m"#);
}

/// Mistakes name what is wrong and what would do.
#[test]
fn mistakes_are_explained() {
    let cut = |call: &str| {
        error(&format!(
            "let m = model();\nlet b = m.cylinder(10.0, 30.0);\nb.drive_recess({call});\nm"
        ))
    };
    let top = r#"faces().facing("z").at_height(30.0)"#;
    for (call, says) in [
        (format!(r#"{top}, "T26""#), "Torx sizes are"),
        (format!("{top}, 5.0"), "a drive is a designation"),
        (format!("{top}, #{{ size: 5.0 }}"), "needs a 'style'"),
        (
            format!(r#"{top}, #{{ style: "tri_wing" }}"#),
            "diameter across the wings",
        ),
        (
            format!(r#"{top}, #{{ style: "hex", size: 4.0, depth: 2.0 }}"#),
            "got 'depth'",
        ),
        (
            format!(r#"{top}, #{{ style: "square", size: 4.0, pin: true }}"#),
            "only hex and torx",
        ),
        (
            r#"axis_at([0.0, 0.0, 30.0], [0.0, 0.0, -1.0]), "H5", #{ at: [0.0, 0.0, 30.0] }"#
                .to_string(),
            "an axis already says",
        ),
        (
            r#"faces().kind("cylinder"), "H5""#.to_string(),
            "give a point on it",
        ),
        (
            r#"axis_at([0.0, 0.0, 30.0], [0.0, 0.0, 1.0]), "H5""#.to_string(),
            "drive recess placement",
        ),
    ] {
        let message = cut(&call);
        assert!(message.contains(says), "{call}\n{message}");
    }
}
