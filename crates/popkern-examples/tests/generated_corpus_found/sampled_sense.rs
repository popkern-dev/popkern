//! Pieces whose region sense the sampled volume misread: the midpoint
//! rule over a face's parameter box, counting only samples inside its
//! trim, is crude on a face covering a sliver of its box, and a fixed
//! 12 x 12 grid read honestly wound pieces inside out
//! (`BRep::settled_wedge_parts` doubles the grid until it settles).

use super::passes;

/// Failed at 71536109 (W3 V cells): a cylinder and a cone frustum crossing
/// tangentially; B - A's lens piece of three faces (plane, cone,
/// cylinder) encloses 0.0148 and the 12 x 12 reading was -8.7e-6, so
/// region sense called its shell inside out and the general glue
/// declined. It passed at the previous contact walk only because the
/// crossing point sat 2e-12 elsewhere.
#[test]
fn a_cylinder_and_a_frustum_crossing_tangentially_keep_their_lens_piece() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"V"},"seed":1,"index":10108164,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.17918445249580134,-0.9367159402241173,0.30075933786638814,-0.000509085359746031],[-0.9692040649662956,0.11558049726084757,-0.21745029111441527,0.005606233465369674],[0.1689272400668071,-0.330460884195064,-0.9285791251048173,0.6877481419426095],[0.0,0.0,0.0,1.0]],"scene":[[0.9233058460503165,-0.0585278089710045,0.3795797811084816,-2.347919175196967],[0.0973007264648106,0.9917238813030597,-0.08376342807344357,2.2196186381776695],[-0.37153584386803024,0.11427265127863472,0.9213592556060975,0.7844314892063755],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-1.1721766446964743,2.250104306401108,1.0229021855228009],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 71536109 (W3 V cells): a ball and a filleted box crossing
/// tangentially; A - B's region sense read -0.053 on the 12 x 12 grid.
#[test]
fn a_ball_and_a_filleted_box_crossing_tangentially_keep_their_difference() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"V"},"seed":1,"index":10090001,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.8493148786603257,0.25845391388850136,0.46028883462659775,0.06371020696419571],[-0.5278768675133323,-0.4105298127496458,-0.7435128012267526,-0.5088767853381913],[-0.0032015044132476314,-0.8744523127303491,0.4851009205619342,-0.12459235120496986],[0.0,0.0,0.0,1.0]],"scene":[[0.9222471569238233,0.36284301708435157,-0.13343585162560165,2.572032364603655],[-0.36078202407248156,0.9317843242814279,0.04017840377075969,-1.4833405639936985],[0.1389118880876938,0.011086837985999373,0.9902426820589911,-1.8650804638319298],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.508135757664446,-1.055403580778817,-1.3521668493732963],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
