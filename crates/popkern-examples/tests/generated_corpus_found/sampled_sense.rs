//! Pieces whose region sense the sampled volume misread: the midpoint
//! rule over a face's parameter box, counting only samples inside its
//! trim, is crude on a face covering a sliver of its box, and a fixed
//! 12 x 12 grid read honestly wound pieces inside out
//! (`BRep::settled_wedge_parts` doubles the grid until it settles). The
//! box itself was projected from boundary points, where a seam's two
//! copies read one angle and a pole any angle: a face bounded by its
//! seam lost half its period (the box is now its pcurves').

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

/// Failed at 44cfb181 (W3 V cells): a ball inside a cylinder, tangent to
/// its wall and crossing it; B - A's ball face, bounded by its seam with
/// both poles inside it, was sampled over u in [0, pi] of its period and
/// its outer shell read -0.38 (the body measures 2.688, B less A and B).
#[test]
fn a_ball_inside_a_cylinder_crossing_its_wall_tangentially_keeps_its_difference() {
    passes(
        r#"{"cell":{"a":"Y","b":"S","config":"V"},"seed":1,"index":10104130,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[-0.5145482989297039,0.06652525166111045,0.8548768560207806,0.121671771435783],[-0.8546535227908058,0.04082760318894585,-0.5175910188547634,0.08426137926522792],[-0.06933544583987364,-0.9969490948434991,0.03584826691646398,-0.9479758997524448],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2000.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.8221065637552916,-0.5693336436839709,-0.9479758997524448],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 44cfb181 (W3 X cells): two balls crossing at a thousandth
/// scale; both differences read shells of negative volume, each ball
/// face sampled over half its seam-bounded period.
#[test]
fn balls_crossing_tangentially_at_a_thousandth_keep_both_differences() {
    passes(
        r#"{"cell":{"a":"S","b":"S","config":"X"},"seed":1,"index":10106145,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.9559849756814038,0.13543913281670178,-0.2602863184519801,-0.38469497605597414],[-0.2286099807162038,0.8998941972034182,-0.3713864706159239,-0.11824926085316301],[0.18392988606630165,0.41454393632216524,0.8912480697707917,-0.05643008038440546],[0.0,0.0,0.0,1.0]],"scene":[[-0.0006601092193949272,-0.00013048073648848046,-0.0007397503605103845,-0.0002451408049109194],[-0.0007054043144136844,-0.00023081096947362678,0.0006701724028764574,0.0017705334194505955],[-0.0002581870865794416,0.0009642100776159045,0.00006031877442017331,0.0013784740998979857],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 44cfb181 (W3 V cells): a ball and a filleted box crossing
/// tangentially; the general policy's A - B read -0.78 and declined.
#[test]
fn a_ball_and_a_filleted_box_crossing_tangentially_glue_their_general_difference() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"V"},"seed":1,"index":10108162,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.7613857134467372,0.5560740960984552,-0.3332767543761325,-0.0969306348224831],[-0.6412194618379935,0.5701753358379367,-0.5135539778468181,-0.20055903175339973],[-0.09554787867554648,0.6047162029004863,0.7906888875090005,0.09925505016298491],[0.0,0.0,0.0,1.0]],"scene":[[-0.5631529598468964,0.5579251814564503,-0.6095721743259503,2.5733806276901037],[-0.26984945331046706,0.5730625251441231,0.7738091591752343,1.8180261623534255],[0.7810505850223286,0.6002656363413019,-0.17216605200808316,-1.7192689602711433],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[2.423719609675291,1.595423947203236,-2.8375488150020596],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed with the pcurve window unclamped (gate w16, built on 44cfb181):
/// a ball and a NURBS sheet crossing tangentially; B - A's ball face of
/// five loops, its pcurves on two branches, spanned u in [1.65, 4 pi]
/// and the overlap was counted twice (shell -1.70).
#[test]
fn a_ball_face_whose_loops_lie_on_two_branches_is_sampled_once() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":10107160,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[-0.8285425423461338,-0.5526039086541543,-0.0902561668959874,0.1335679813813086],[0.10098409732327807,-0.30602540136719836,0.9466523468548782,0.19275583751424308],[-0.5507444667088431,0.7752273046392241,0.3093592709640296,-0.03255746878691229],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":2.0,"rung":{"offset":2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.1315154414626396,1.3384391940658098,0.3889527123511957],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
