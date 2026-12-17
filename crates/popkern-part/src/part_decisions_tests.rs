//! A Part carries what its operation decided and what was checked on
//! its body (FD2 S4).

use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_core::validation::CheckProfile;

use crate::part::Part;

fn cube_part(dx: f64) -> Part {
    let tol = Tolerance::default();
    let brep = BRep::unit_cube(tol)
        .and_then(|b| b.transform(&Transform3::translation(dx, dx, dx)))
        .unwrap_or_else(|e| panic!("{e}"));
    Part::from_brep(brep, tol, "cube").unwrap_or_else(|e| panic!("{e}"))
}

#[test]
fn a_part_holds_its_operations_decisions_and_its_bodys_report() {
    let (a, b) = (cube_part(0.0), cube_part(0.5));
    let (union, outer) = popkern_core::decision::record(|| a.union(&b));
    let union = union.unwrap_or_else(|e| panic!("{e}"));
    assert!(!outer.records().is_empty(), "the boolean decided something");
    assert_eq!(
        union.decisions(),
        &outer,
        "the Part keeps its operation's whole log"
    );
    let report = union.check_report().unwrap_or_else(|| panic!("no report"));
    assert!(report.covers(CheckProfile::Serving));
    assert!(report.clean_where_measured(), "{:?}", report.errors());
    assert!(union.check_full().clean_where_measured());
}
