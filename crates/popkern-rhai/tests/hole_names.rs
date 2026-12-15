//! Tapped and clearance holes name what they leave (PK-1415): a later
//! feature picks the body's faces and edges, and the hole's own, after
//! either hole, as after a plain subtraction.

use popkern_rhai::ScriptHost;

fn run(script: &str) {
    if let Err(e) = ScriptHost::new().run(script, "hole_names.rhai") {
        panic!("{e}\n{script}");
    }
}

/// A clearance hole, then a fillet on the block's top edge and a chamfer
/// on the hole's own rim.
#[test]
fn features_after_a_clearance_hole_find_their_edges() {
    run(r#"
let m = model();
let b = m.box(20.0, 20.0, 6.0);
b = b.clearance_hole(axis_at([10.0, 10.0, 6.0], [0.0, 0.0, -1.0]), "M4", through_all(), #{ fit: "normal" });
b = b.fillet(edges().at_height(6.0).direction("x").straight().chord_length_between(19.0, 21.0), 1.0);
b = b.chamfer(edges().at_height(6.0).circular(), 0.3);
m.assert_watertight();
m"#);
}

/// A tapped hole, then a fillet on the block's top edge and a face of
/// the block picked for a second hole.
#[test]
fn features_after_a_tapped_hole_find_their_faces_and_edges() {
    run(r#"
let m = model();
let b = m.box(20.0, 20.0, 6.0);
b = b.tapped_hole(axis_at([6.0, 10.0, 6.0], [0.0, 0.0, -1.0]), "M4", through_all(), #{ clearance: 0.1 });
b = b.fillet(edges().at_height(6.0).direction("x").straight().chord_length_between(19.0, 21.0), 1.0);
b = b.drive_recess(faces().facing("z").at_height(6.0), "H3", #{ at: [15.0, 10.0, 6.0] });
m.assert_watertight();
m"#);
}

/// PK-958: a bore a clearance hole cuts along x is named, so a label
/// takes it (the generative bracket's keep list), and a later feature
/// selects a labelled bore. Failed with "1 of 1 matched faces carry no
/// stable name" before holes named their results (PK-1415). The moved
/// bore is cut without its entry chamfer: `offset_faces` moves only
/// faces whose neighbours stand square to them, and the chamfer's cone
/// leans onto its bore.
#[test]
fn a_clearance_bore_takes_a_label() {
    run(r#"
let m = model();
let space = m.box(30.0, 20.0, 20.0);
space = space.clearance_hole(axis_at([0.0, 10.0, 10.0], [1.0, 0.0, 0.0]), "M4", through_all());
m.label_face("bore", faces().kind("cylinder").at_height(10.0));
space = space.clearance_hole(axis_at([15.0, 4.0, 20.0], [0.0, 0.0, -1.0]), "M3", through_all(), #{ entry_chamfer: false });
m.label_face("plain_bore", faces().kind("cylinder").except(faces().labeled("bore")));
space = space.offset_faces(faces().labeled("plain_bore"), 0.1);
m.assert_watertight();
m"#);
}
