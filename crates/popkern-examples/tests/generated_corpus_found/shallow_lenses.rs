//! Pinned lenses an operand crosses shallowly, inside both faces: the
//! intersector's seeding must reach them and its march must follow
//! their tips.

use super::passes;

/// Failed at e9ca09c1 (W3 E cells): a cone 1e-2 into a cylinder of
/// radius 0.8 across its seam crosses it in a closed loop inside both
/// faces. The seeding culled patch pairs by boxes of nets lying inside
/// their surfaces (the cone's began at x = 0.830 where it reaches
/// 0.777), no candidate survived, the pair met in no curve and the
/// common declined as empty (`intersection/analytic_patch_box.rs`).
#[test]
fn a_lens_inside_a_cylinder_and_a_cone_is_seeded() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"E"},"seed":1,"index":10096063,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.9213797345783237,0.25296107879532026,-0.2950763923513458,1.6499949012303694],[-0.0241385416170124,0.720498134107758,0.6930366293031296,0.19504796311779396],[0.3879132835015854,0.6456726193373445,-0.6577462680403983,-0.08131119283498212],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-10000.0,"rung":{"offset":-10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.7999693520926641,-0.0070025504242261505,0.1182562536417664],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at e9ca09c1 (W3 E cells): a cone and a frustum a thousand
/// across, ten tolerances into each other, cross in a lens met at a
/// shallow angle. The march stepped by the surfaces' curvature sum,
/// which bounds the curve's only where they meet steeply; B - A left a
/// vertex of valence one (`adaptive_step::curve_curvature`).
#[test]
fn a_long_lens_between_two_cones_keeps_its_tips() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"E"},"seed":1,"index":10092019,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.8777135402090468,0.08130774615352557,0.47223721978380323,-2.0441619292927204],[-0.4696628643763622,-0.3414642416258814,-0.8141369451859144,0.5381436575078544],[0.09505648404760803,-0.9363713056828983,0.33789501732670063,-1.2250903782117548],[0.0,0.0,0.0,1.0]],"scene":[[-130.65466788004892,789.2107756497235,-600.0630878162032,2594.5270656033176],[-415.8564005340005,505.80820695022356,755.7919766157256,387.36328521465066],[899.9960066000623,348.28782548369753,262.1121491342561,808.7810502063672],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":-10.0,"rung":{"offset":-10.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[3563.8760499418204,-15.290689810109257,-664.5312136778949],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
