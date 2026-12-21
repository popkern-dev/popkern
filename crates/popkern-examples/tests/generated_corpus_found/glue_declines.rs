//! Pinned scenes of a result whose coincident copies the glue cannot
//! join: what the boolean reports in their place.

use super::passes;

/// Failed at the first build of audit G2 (2026-12-06, tier scene 13755):
/// a ball inside a box touching its face (B's pole a millionth off the
/// touch); A - B holds coincident copies at the touch whose glue
/// declined on the ring's radial order alone (the stations disagree),
/// and the boolean declined `VertexIdentityDefect` where the copies are
/// one place, the result's contact (`zero_thickness_contacts`: a radial
/// order decline keeps the copies as contacts, `NonManifoldResult`).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn copies_whose_ring_is_unordered_are_the_results_contact() {
    passes(
        r#"{"cell":{"a":"S","b":"B","config":"I"},"seed":1,"index":20180,"variant_a":2,"variant_b":1,"b_scale":0.37250239730177903,"place_b":[[-0.3382967095330486,0.9368281459401174,-0.0889289676849685,0.08988413398985336],[-0.8790626452617016,-0.2808742818049822,0.38517334217990107,-0.38930831011358663],[0.3358633680897811,0.20847700783284812,0.9185494734528191,-0.9284099912680781],[0.0,0.0,0.0,1.0]],"scene":[[-0.6209131400041638,-0.20709102558360754,0.7560292188089686,-2.7268408510869717],[0.7701459191094386,0.01858242818458511,0.6375970174348707,-2.397671120421066],[-0.1460894789136023,0.978145183745999,0.1479522344044113,1.2785672582242755],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-6}},"aligned":true,"shift":0.0,"contact":[-3.664703252641735,-3.1317373531104957,0.5426590562214169],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
