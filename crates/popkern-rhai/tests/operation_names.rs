//! Every operation names what it leaves: whatever feature came last, a
//! later one can pick any face and edge of the body (PK-1465). And every
//! operation says where each came from: a piece of a body it was given,
//! made from an entity of one, or new (PK-1426).

use popkern_rhai::ScriptHost;

/// Unnamed (faces, edges, vertices) over the bodies `script` serves, and
/// how many faces it looked at.
fn unnamed(script: &str) -> ([usize; 3], usize) {
    let mut host = ScriptHost::new();
    let run = host
        .run(script, "operation_names.rhai")
        .unwrap_or_else(|e| panic!("{e}\n{script}"));
    let parts = run.model.expect("model").to_parts_all().expect("parts");
    let mut out = [0; 3];
    let mut faces = 0;
    for part in &parts {
        let b = part.brep();
        faces += b.faces.len();
        out[0] += b.faces.values().filter(|f| f.name.is_none()).count();
        out[1] += b.edges.values().filter(|e| e.name.is_none()).count();
        out[2] += b.vertices.values().filter(|v| v.name.is_none()).count();
    }
    (out, faces)
}

/// Names two faces, two edges or two vertices of one body share, over the
/// bodies `script` serves.
fn shared(script: &str) -> usize {
    let mut host = ScriptHost::new();
    let run = host
        .run(script, "operation_names.rhai")
        .unwrap_or_else(|e| panic!("{e}\n{script}"));
    let parts = run.model.expect("model").to_parts_all().expect("parts");
    let mut out = 0;
    for part in &parts {
        let b = part.brep();
        let kinds: [Vec<_>; 3] = [
            b.faces.values().filter_map(|f| f.name).collect(),
            b.edges.values().filter_map(|e| e.name).collect(),
            b.vertices.values().filter_map(|v| v.name).collect(),
        ];
        for ids in kinds {
            let distinct: std::collections::BTreeSet<_> = ids.iter().map(|id| id.0).collect();
            out += ids.len() - distinct.len();
        }
    }
    out
}

const BLOCK: &str = "let b = m.box(20.0, 20.0, 10.0);\n";

/// Each operation by name, with a script that ends in it.
fn operations() -> Vec<(&'static str, String)> {
    let on_block = |op: &str| format!("{BLOCK}{op}");
    let round =
        "b = b.fillet(edges().straight().direction(\"y\").at_vertex([20.0, 0.0, 10.0]), 2.0);\n";
    let slot = "b = b.subtract(m.tool(|m| m.box(2.0, 30.0, 20.0, #{ at: [6.0, -5.0, -5.0] })));\n";
    vec![
        ("box", on_block("")),
        ("cylinder", "m.cylinder(5.0, 10.0);".into()),
        ("cone", "m.cone(5.0, 2.0, 10.0);".into()),
        ("sphere", "m.sphere(5.0);".into()),
        ("torus", "m.torus(10.0, 2.0);".into()),
        ("extrude", "m.profile(xy()).rect(10.0, 8.0).sketch(\"s\").extrude(blind(6.0));".into()),
        ("revolve", "m.profile(xz()).path(6.0, -2.0).line_to(8.0, -2.0).line_to(8.0, 2.0).line_to(6.0, 2.0).close().sketch(\"h\").revolve(axis_at([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), full_circle());".into()),
        ("sweep", "let w = m.wire_arc([20.0, 0.0, 0.0], [0.0, 20.0, 0.0], [-20.0, 0.0, 0.0]);\nm.profile(xz_at(0.0)).rect(2.0, 2.0).sketch(\"sq\");\nm.profile(plane_at([20.0, 0.0, 0.0], [0.0, 1.0, 0.0])).rect(2.0, 2.0).sketch(\"at\").sweep(w);".into()),
        ("fillet", on_block(round)),
        ("chamfer", on_block("b = b.chamfer(edges().straight().direction(\"y\").at_vertex([20.0, 0.0, 10.0]), 2.0);")),
        ("boolean", on_block("b = b.subtract(m.tool(|m| m.cylinder(3.0, 12.0, #{ at: [10.0, 10.0, -1.0] })));")),
        ("split", on_block("b.split([m.tool(|m| m.sheet_rect(60.0, 60.0, #{ at: [0.0, 0.0, 5.0] }))]);")),
        ("shell", on_block("b = b.shell(faces().at_height(10.0), 1.0);")),
        ("thicken", "let s = m.sheet_rect(20.0, 30.0);\ns = s.thicken(1.0);".into()),
        ("delete_faces", on_block(&format!("{round}b = b.delete_faces(faces().kind(\"cylinder\"));"))),
        ("delete_faces, a concave round", "let b = m.cylinder(8.0, 4.0, #{ at: [0.0, 0.0, -4.0] });\nb = b.union(m.tool(|m| m.cylinder(3.0, 8.0)));\nb = b.fillet(edges().between(\"cylinder\", \"plane\").at_height(0.0), 1.0);\nb = b.delete_faces(faces().kind(\"torus\"));".into()),
        ("offset_faces", on_block("b = b.offset_faces(faces().facing(\"z\"), 1.0);")),
        ("offset_faces inward", on_block("b = b.offset_faces(faces().facing(\"z\"), -1.0);")),
        ("offset_faces, carrying a round", on_block(&format!("{round}b = b.offset_faces(faces().facing(\"z\").at_height(10.0), 6.0);"))),
        ("offset_solid", on_block("b = b.offset_solid(1.0, #{ join: \"intersection\" });")),
        ("offset_solid, arcs", on_block("b = b.offset_solid(1.0);")),
        ("offset_solid inward", on_block("b = b.offset_solid(-1.0);")),
        ("remove_faces", on_block("b = b.remove_faces(faces().facing(\"z\"));")),
        ("draft", on_block("b = b.draft(faces().facing(\"x\"), 5.0, xy());")),
        ("tapped_hole", on_block("b = b.tapped_hole(axis_at([10.0, 10.0, 10.0], [0.0, 0.0, -1.0]), \"M4\", through_all());")),
        ("clearance_hole", on_block("b = b.clearance_hole(axis_at([10.0, 10.0, 10.0], [0.0, 0.0, -1.0]), \"M4\", through_all());")),
        ("drive_recess", on_block("b = b.drive_recess(faces().facing(\"z\"), \"H3\");")),
        ("bolt", "m.bolt(\"M6\", 8.0, #{ thread_length: 5.0 });".into()),
        ("nut", "m.nut(\"M6\");".into()),
        ("threaded_rod", "m.threaded_rod(\"M6\", 4.0);".into()),
        ("hinge", "m.hinge(\"butt\", 60.0, #{ knuckles: 3, clearance: 0.2, screw: \"M3\" });".into()),
        ("hinge, print in place", "m.hinge(\"print_in_place\", 50.0);".into()),
        ("living_hinge", "m.living_hinge(\"slotted\", 12.0, 40.0, #{ slot_width: 0.4 });".into()),
        ("living_hinge, straight", "m.living_hinge(\"straight\", 10.0, 30.0, #{ web: 0.3 });".into()),
        ("translate", on_block("b.translate(1.0, 2.0, 3.0);")),
        ("nary_boolean", on_block("b.nary_boolean([m.tool(|m| m.cylinder(3.0, 30.0, #{ at: [5.0, 5.0, -5.0] })), m.tool(|m| m.cylinder(3.0, 30.0, #{ at: [8.0, 5.0, -5.0] }))], at_least(2));")),
        ("imprint", on_block("b.imprint(m.tool(|m| m.cylinder(3.0, 30.0, #{ at: [10.0, 10.0, -5.0] })));")),
        ("keep_pieces", on_block(&format!("{slot}b.keep_pieces(largest(1));"))),
        ("separate_pieces", on_block(&format!("{slot}b.separate_pieces(containing([1.0, 10.0, 5.0]));"))),
        ("split into bodies that touch", on_block("b.union(m.tool(|m| m.box(5.0, 5.0, 10.0, #{ at: [20.0, 20.0, 0.0] })), #{ non_manifold: \"split_to_manifold\" });")),
        ("loft", "let a = m.tool(|m| m.profile(xy()).circle(3.0).sketch(\"a\"));\nlet b = m.tool(|m| m.profile(xy_at(6.0)).circle(2.0).sketch(\"b\"));\nm.loft([a, b]);".into()),
        ("pipe", on_block("b.pipe(edges().straight().direction(\"y\").at_vertex([20.0, 0.0, 10.0]), 0.5);")),
        ("helical_sweep", "m.profile(xy()).circle(0.5).sketch(\"wire\").helical_sweep(axis_at([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 4.0, 2.0, 3.0);".into()),
        ("seam hinge", "let base = m.box(60.0, 40.0, 20.0, #{ at: [-30.0, -20.0, 0.0] });\nlet lid = m.box(60.0, 40.0, 5.0, #{ at: [-30.0, -20.0, 20.0] });\nm.hinge_bodies(\"butt\", base, lid, axis(edges().straight().direction(\"x\").at_height(20.0).at_vertex([30.0, 20.0, 20.0])), #{ knuckles: 5, pin: 2.0, wall: 1.0, clearance: 0.3 });".into()),
        ("generative", "let b = m.box(12.0, 4.0, 4.0);\nb.generative(#{ supports: [#{ faces: faces().facing_neg(\"x\"), kind: \"fixed\" }], loads: [#{ faces: faces().facing(\"x\"), force: 10.0, direction: [0.0, 0.0, -1.0] }], keep: [faces().facing_neg(\"x\"), faces().facing(\"x\")], volume_fraction: 0.5, filter: 1.5, keep_depth: 1.0, cell: 1.0, max_iterations: 40 });".into()),
    ]
}

#[test]
fn every_operation_names_every_face_and_edge() {
    let mut bad = Vec::new();
    for (what, body) in operations() {
        let ([f, e, v], faces) = unnamed(&format!("let m = model();\n{body}\nm"));
        if faces == 0 || f + e + v > 0 {
            bad.push(format!(
                "{what}: {f} of {faces} faces, {e} edges, {v} vertices unnamed"
            ));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn every_operation_names_every_entity_apart() {
    let mut bad = Vec::new();
    for (what, body) in operations() {
        let shared = shared(&format!("let m = model();\n{body}\nm"));
        if shared > 0 {
            bad.push(format!("{what}: {shared} names shared"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// How many entities each feature of `script` left without saying where
/// they came from, by operation.
fn unsaid(script: &str) -> Vec<String> {
    let mut host = ScriptHost::new();
    let run = host
        .run(script, "operation_origins.rhai")
        .unwrap_or_else(|e| panic!("{e}\n{script}"));
    let model = run.model.expect("model");
    let report = model.report();
    let rows = report.features.iter();
    rows.flat_map(|row| {
        row.decisions
            .by_site("HistoryUnstated")
            .map(|r| format!("{}: {}", row.operation, r.render()))
    })
    .collect()
}

#[test]
fn every_operation_says_where_each_entity_came_from() {
    let mut bad = Vec::new();
    for (what, body) in operations() {
        for unsaid in unsaid(&format!("let m = model();\n{body}\nm")) {
            bad.push(format!("{what}: {unsaid}"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The reported case: a feature picks an edge after faces were deleted or
/// moved.
#[test]
fn a_fillet_follows_operations_that_dropped_names() {
    let round =
        "b = b.fillet(edges().straight().direction(\"y\").at_vertex([20.0, 0.0, 10.0]), 2.0);\n";
    for before in [
        format!("{round}b = b.delete_faces(faces().kind(\"cylinder\"));"),
        "b = b.offset_faces(faces().facing(\"z\"), 1.0);".to_string(),
    ] {
        let script = format!(
            "let m = model();\n{BLOCK}{before}\nb = b.fillet(edges().straight().direction(\"z\").at_vertex([0.0, 0.0, 0.0]), 1.0);\nm"
        );
        assert_eq!(unnamed(&script).0, [0; 3]);
    }
}

/// A document saved under scheme 7 keeps its rules: the body a face
/// deletion left had no names there, and names minted after it would
/// change if it did.
#[test]
fn a_scheme_seven_document_replays_as_it_did() {
    let script =
        format!("let m = model();\n{BLOCK}b = b.offset_faces(faces().facing(\"z\"), 1.0);\nm");
    let mut host = ScriptHost::new();
    let run = host.run(&script, "scheme.rhai").expect("runs");
    let saved = run.model.expect("model").tree().save().expect("saves");
    let text = String::from_utf8(saved).expect("utf8");
    for (scheme, named) in [(9, 6), (8, 6), (7, 0)] {
        let text = text.replace(
            "\"naming_scheme\":9",
            &format!("\"naming_scheme\":{scheme}"),
        );
        let mut tree = popkern_history::FeatureTree::load(text.as_bytes()).expect("loads");
        tree.replay().expect("replays");
        let got: usize = tree
            .bodies()
            .into_iter()
            .filter_map(|b| tree.body_brep(b))
            .flat_map(|b| b.faces.values())
            .filter(|f| f.name.is_some())
            .count();
        assert_eq!(got, named, "scheme {scheme}");
    }
}
