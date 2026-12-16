//! A full check of a large body names the face pairs the
//! self-intersection check's pair budget left untested (FD2, design
//! `check-reports.md` §5.3): the impeller has more candidate pairs than
//! the budget, and `validate_all` returning nothing does not make it
//! checked clean.

use popkern_core::validation::{BodyCheck, CheckOutcome, CheckProfile, EntityRef};
use popkern_io::{StepImportOptions, import_step};

#[test]
fn the_impeller_report_names_the_pairs_past_the_self_intersection_budget() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/analysis/gallery/centrifugal_impeller.step"
    );
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let imported = import_step(&bytes, &StepImportOptions::default())
        .unwrap_or_else(|e| panic!("import: {e}"));
    let body = imported
        .document
        .products
        .iter()
        .flat_map(|p| p.shapes.iter())
        .flat_map(|s| s.solids.iter())
        .max_by_key(|b| b.faces.len())
        .unwrap_or_else(|| panic!("no solid"));
    assert!(
        body.validate_all().is_empty(),
        "valid as far as it was checked"
    );
    let report = body.check_profile(CheckProfile::Full);
    let Some(CheckOutcome::PassedWhereMeasured { unmeasured }) =
        report.outcome(BodyCheck::SelfIntersection)
    else {
        panic!(
            "self-intersection: {:?}",
            report.outcome(BodyCheck::SelfIntersection)
        );
    };
    assert!(
        unmeasured.len() > 50
            && unmeasured
                .iter()
                .all(|e| matches!(e, EntityRef::FacePair(..))),
        "{} untested",
        unmeasured.len()
    );
    assert!(report.clean_where_measured());
    assert!(!report.checked_clean(), "pairs nobody tested are not clean");
}
