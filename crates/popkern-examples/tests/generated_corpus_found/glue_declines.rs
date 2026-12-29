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
fn copies_whose_ring_is_unordered_are_the_results_contact() {
    passes(
        r#"{"cell":{"a":"S","b":"B","config":"I"},"seed":1,"index":20180,"variant_a":2,"variant_b":1,"b_scale":0.37250239730177903,"place_b":[[-0.3382967095330486,0.9368281459401174,-0.0889289676849685,0.08988413398985336],[-0.8790626452617016,-0.2808742818049822,0.38517334217990107,-0.38930831011358663],[0.3358633680897811,0.20847700783284812,0.9185494734528191,-0.9284099912680781],[0.0,0.0,0.0,1.0]],"scene":[[-0.6209131400041638,-0.20709102558360754,0.7560292188089686,-2.7268408510869717],[0.7701459191094386,0.01858242818458511,0.6375970174348707,-2.397671120421066],[-0.1460894789136023,0.978145183745999,0.1479522344044113,1.2785672582242755],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-6}},"aligned":true,"shift":0.0,"contact":[-3.664703252641735,-3.1317373531104957,0.5426590562214169],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Where a ball touches a cone from inside, both bodies' edges leave the touch
/// nearly along each other, and for 1.4e-7 of their length lie inside each
/// other's faces: read as a contact along a curve, its far end had no vertex
/// on the ball and the glue declined. A run no longer than the edge's place is
/// known there is the touch itself.
#[test]
fn edges_leaving_a_touch_are_no_contact_along_a_curve() {
    passes(
        r#"{"cell":{"a":"C","b":"S","config":"V"},"seed":1,"index":20184,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.43657502292414885,0.0973088668585618,-0.8943898667748208,0.14520729644506802],[-0.23347176013071316,-0.9723292167402705,0.00817505319364227,-0.0013272531117872327],[-0.8688458934588146,0.212383800474412,0.44721352250999685,-1.3810514498605566],[0.0,0.0,0.0,1.0]],"scene":[[0.306418274050056,-0.41993053438434785,0.8542635352277779,-0.374716693098037],[-0.250560718959653,0.8302033578364019,0.4979776207336884,-2.8060407093005812],[-0.9183284638094404,-0.3666343286284571,0.14917138341033778,2.4714300909568765],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-7}},"aligned":true,"shift":0.0,"contact":[-1.3892169647761514,-3.0096320112943484,3.1503718785249144],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A cone's cap cut by a vase's base: the curve of the cut and the piece of the
/// cap's rim beside it run between the same two points, up to 0.2 apart. The
/// curve's middle was looked for on the base and found 0.27 off, the two were
/// taken for one edge, and an edge of the result lay 0.16 off its face.
#[test]
fn a_cut_and_the_rim_between_the_same_two_points_are_two_edges() {
    passes(
        r#"{"cell":{"a":"C","b":"R","config":"V"},"seed":1,"index":10111189,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.9110158255768745,-0.3668704977503924,0.18829817691328074,-0.022027285531902807],[-0.2625339471065398,-0.16386884373491611,0.9509063721889986,0.425269319130938],[-0.31800328955082585,-0.9157254173240803,-0.2456030698128439,-1.6769923805135822],[0.0,0.0,0.0,1.0]],"scene":[[-0.4209993698380031,0.1704454262428139,0.890902849512173,-0.6396400790672008],[-0.2391770667419798,0.9265660497593984,-0.2902924149507984,1.5347058011461865],[-0.8749593483932306,-0.33529645406143127,-0.3493170859736519,-1.837364359809101],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-1.116080189652962,2.5716140557390363,-0.7981266205764386],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
