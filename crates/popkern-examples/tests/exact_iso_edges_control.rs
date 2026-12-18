//! Negative control for the exact iso-curve edges (FD3 S3,
//! `Mechanism::ExactIsoEdges`): a block corner rounded 8, then a rim
//! chain rounded 3 running into it. The rim strip's torus ends on the
//! corner's cylinder, both holding one circle; the sampled edge between
//! them is a cubic 4.3e-4 off both. With the mechanism the edge takes
//! the circle and the fillet serves; without it the blend declines.

use popkern_core::mechanism::{Mechanism, with_disabled};

const SCRIPT: &str = r#"
let m = model(#{ unit: `m` });
let b = m.profile(xy()).rect(60.0, 40.0).sketch("block").extrude(blind(20.0));
b = b.fillet(edges().straight().direction("z").at_vertex([30.0, 20.0, 0.0]), 8.0, #{ label: "corner" });
let three = edges().at_height(20.0).at_vertex([22.0, 20.0, 20.0]).or(edges().at_height(20.0).at_vertex([30.0, 12.0, 20.0]));
b = b.fillet(three.or(edges().straight().direction("z").at_vertex([30.0, -20.0, 0.0])).or(edges().at_height(20.0).straight().direction("x").at_vertex([30.0, -20.0, 20.0])), 3.0, #{ label: "rim" });
m.assert_watertight();
m
"#;

fn run() -> Result<(), String> {
    popkern_rhai::ScriptHost::new()
        .run(SCRIPT, "corner_chain.rhai")
        .map(|_| ())
        .map_err(|e| e.to_string())
}

#[test]
fn a_strip_ending_on_a_cylinder_takes_the_circle_both_hold() {
    run().expect("serves with the mechanism");
    let off = with_disabled(&[Mechanism::ExactIsoEdges], run);
    let reason = off.expect_err("declines without the mechanism");
    assert!(reason.contains("fillet"), "{reason}");
}
