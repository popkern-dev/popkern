//! The propeller's volume against OpenCASCADE (PK-818, PK-872, PK-1455).
//!
//! Its hub holes are bounded by blade-root edges fitted to curved
//! intersections: a measure that chords them, or that ends on something
//! other than the trims, shows here first (straight chords once left
//! +4e-4, mesh slivers 2.4e-7).
//!
//! The script is drawn in metres. As a part of a millimetre its trims
//! stray by up to the resolution, 1e-5 of its own unit, and both kernels'
//! readings scatter with them: OCC's areas of the three blades, copies of
//! one another, differ by 1.2e-5 relative there and by 6e-9 here.
//!
//! Reference: OCC BRepGProp's adaptive volume (1e-11) of the STEP
//! exported in metres, 30047405.263962355 mm3 (2026-12-22). Measured
//! 4.5e-10 off by the trims' boundary integrals.

use popkern_rhai::ScriptHost;

#[test]
fn the_propeller_volume_matches_opencascade() {
    let drawn = include_str!("../examples/propeller.rhai");
    let source = drawn.replacen("model()", "model(#{ unit: `m` })", 1);
    assert_ne!(source, drawn, "the script names its unit itself now");
    let mut run = ScriptHost::new()
        .run(&source, "propeller.rhai")
        .unwrap_or_else(|e| panic!("{}", e.render()));
    let parts = run
        .model
        .take()
        .expect("model")
        .to_parts_all()
        .expect("parts");
    let volume = popkern_measure::body_volume(parts[0].brep()).expect("volume");
    let occ = 30_047_405.263_962_355 * 1e-9;
    let rel = (volume - occ) / occ;
    assert!(
        rel.abs() < 5e-9,
        "propeller volume {volume} vs OCC {occ} ({rel:e})"
    );
}
