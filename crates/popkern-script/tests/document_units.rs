//! A document's length unit is how its literals are read and written,
//! never its precision (docs/architecture/fixed-resolution.md): every
//! length crosses into the kernel in metres, the kernel resolves 1e-8 m
//! whatever the unit, and the unit is saved with the document.

use popkern_core::resolution;
use popkern_core::tolerance::Tolerance;
use popkern_history::unit::Unit;
use popkern_script::prelude::*;

fn slab(model: Model, name: &str) -> Model {
    let mut m = model;
    m.profile(Plane::XY)
        .rect(2.0, 2.0)
        .sketch(name)
        .expect("sketch")
        .extrude(&mut m, End::Blind(1.0.into()))
        .expect("extrude");
    m
}

fn top(m: &mut Model) -> f64 {
    let brep = m.to_brep().expect("brep");
    brep.vertices
        .values()
        .map(|v| v.position.z)
        .fold(f64::NEG_INFINITY, f64::max)
}

#[test]
fn every_unit_builds_at_the_kernel_resolution() {
    for unit in [Unit::Millimeters, Unit::Meters, Unit::Inches] {
        let _model = Model::new().unit(unit);
        assert_eq!(
            Tolerance::default().linear(),
            resolution::LINEAR,
            "{unit:?}"
        );
    }
    assert_eq!(
        Model::new().length_unit(),
        Unit::Millimeters,
        "mm by default"
    );
}

#[test]
fn a_literal_is_a_length_in_the_document_unit() {
    let cases = [
        (Unit::Millimeters, 1e-3),
        (Unit::Meters, 1.0),
        (Unit::Inches, 0.0254),
    ];
    for (unit, metres) in cases {
        let mut m = slab(Model::new().unit(unit), "slab");
        let z = top(&mut m);
        assert!(
            (z - metres).abs() <= 1e-15 * metres.max(1.0),
            "{unit:?}: top at {z} m"
        );
    }
}

#[test]
fn a_saved_document_keeps_its_unit() {
    // Failing state: an opened document read every later literal in
    // millimetres, whatever unit it was authored in.
    for unit in [Unit::Meters, Unit::Inches, Unit::Millimeters] {
        let bytes = slab(Model::new().unit(unit), "slab")
            .to_pkn_bytes()
            .expect("save");
        let mut opened = Model::from_pkn_bytes(&bytes).expect("open");
        assert_eq!(opened.length_unit(), unit);
        let before = top(&mut opened);
        let mut again = slab(opened, "again");
        assert_eq!(
            top(&mut again),
            before,
            "{unit:?}: a new literal in the same unit"
        );
    }
}
