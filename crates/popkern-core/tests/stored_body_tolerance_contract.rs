//! Bodies stored before the tolerance contract replay under it (plan T3,
//! PK-1386). The certify fixtures were serialized in 2026-10, under the
//! old vertex <= edge rule with blanket 1e-6 face and entity stamps and no
//! contract version: loading one settles every edge and vertex, so the
//! census reads no end or tube past a ball and no under-stamped edge.

use popkern_core::topology::BRep;
use popkern_core::topology::tolerance_policy::TOLERANCE_CONTRACT;

fn stored_body(name: &str) -> BRep {
    let path = format!(
        "{}/tests/fixtures/certify/{name}.fixture.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).expect("fixture readable");
    let doc: serde_json::Value = serde_json::from_str(&text).expect("fixture is JSON");
    assert!(
        doc["brep"].get("tolerance_contract").is_none(),
        "{name} must predate the contract"
    );
    serde_json::from_value(doc["brep"].clone()).expect("stored body loads")
}

#[test]
fn a_body_stored_before_the_contract_settles_on_load() {
    for name in ["pyramid5_g2", "boss_plate_g2"] {
        let body = stored_body(name);
        assert_eq!(body.tolerance_contract, TOLERANCE_CONTRACT, "{name}");
        let census = body.tolerance_census();
        assert_eq!(census.ends_past_ball, 0, "{name}: {census:?}");
        assert_eq!(census.tubes_past_ball, 0, "{name}: {census:?}");
        assert_eq!(census.under_stamped_edges, 0, "{name}: {census:?}");
        assert_eq!(census.unmeasured_fins, 0, "{name}: {census:?}");
    }
}
