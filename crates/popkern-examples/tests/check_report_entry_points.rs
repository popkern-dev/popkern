//! Every kernel entry point keeps a check report on the bodies it
//! returns (FD2 S3, design `check-reports.md` §7.2): a constructor, a
//! boolean, a fillet, a shell and a STEP import, each through its public
//! entry point. `structural_check_entry_points` holds that every entry
//! point's body is the `kept_report!` wrapper; these show the wrapper's
//! report on real results, and that an edit after it is not covered.

use popkern_core::geometry::{Point3, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::validation::{CheckProfile, CheckReport};

fn assert_kept(body: &BRep, what: &str) -> CheckReport {
    let report = body
        .check_report()
        .unwrap_or_else(|| panic!("{what}: no current report"))
        .clone();
    assert!(
        report.covers(CheckProfile::Serving),
        "{what}: {:?}",
        report.profile()
    );
    report
}

#[test]
fn a_constructor_returns_a_checked_body() {
    let cube = BRep::unit_cube(Tolerance::default()).unwrap_or_else(|e| panic!("{e}"));
    let report = assert_kept(&cube, "unit cube");
    assert!(report.clean_where_measured());
}

#[test]
fn a_boolean_returns_a_checked_body_and_an_edit_after_it_is_not_covered() {
    let tol = Tolerance::default();
    let a = BRep::unit_cube(tol).unwrap_or_else(|e| panic!("{e}"));
    let b = BRep::unit_cube(tol)
        .unwrap_or_else(|e| panic!("{e}"))
        .transform(&Transform3::translation(0.5, 0.5, 0.5))
        .unwrap_or_else(|e| panic!("{e}"));
    let mut union = popkern_bool::union(a, b, tol, None).unwrap_or_else(|e| panic!("{e}"));
    let report = assert_kept(&union, "union");
    assert!(report.clean_where_measured(), "{:?}", report.errors());
    let v = union.vertices.keys().next().unwrap_or_default();
    let p = union.vertices[v].position;
    union.set_vertex_position(v, Point3::new(p.x + 1e-3, p.y, p.z));
    assert!(
        union.check_report().is_none(),
        "an edit after the boolean is not covered"
    );
}

#[test]
fn a_fillet_returns_a_checked_body() {
    let tol = Tolerance::default();
    let cube = BRep::unit_cube(tol).unwrap_or_else(|e| panic!("{e}"));
    let edge = cube.edges.keys().next().unwrap_or_default();
    let filleted =
        popkern_blend::fillet_edge(&cube, edge, 0.1, tol, None).unwrap_or_else(|e| panic!("{e}"));
    assert_kept(&filleted.brep, "fillet");
}

#[test]
fn a_shell_returns_a_checked_body() {
    let tol = Tolerance::default();
    let cube = BRep::unit_cube(tol).unwrap_or_else(|e| panic!("{e}"));
    let top = cube.faces.keys().next().unwrap_or_default();
    let shelled = popkern_shell::shell(
        &cube,
        0.1,
        popkern_shell::ShellDirection::Inward,
        &[top],
        &[],
        &popkern_shell::ShellOptions::default(),
        tol,
        None,
    )
    .unwrap_or_else(|e| panic!("{e}"));
    assert_kept(&shelled.brep, "shell");
}

#[test]
fn a_step_import_returns_checked_solids() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/analysis/gallery/polyhedral_dice.step"
    );
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let imported = popkern_io::import_step(&bytes, &popkern_io::StepImportOptions::default())
        .unwrap_or_else(|e| panic!("{e}"));
    let solids: Vec<&BRep> = imported
        .document
        .products
        .iter()
        .flat_map(|p| p.shapes.iter())
        .flat_map(|s| s.solids.iter())
        .collect();
    assert!(!solids.is_empty());
    for solid in solids {
        assert_kept(solid, "imported solid");
    }
}
