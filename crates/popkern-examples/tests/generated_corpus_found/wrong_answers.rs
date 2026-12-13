//! Wrong answers the hardening step found on the tier (PK-1397): each
//! scene served a body of the wrong volume, valid by every check.

use super::passes;

/// CF-E 6695, a thousandth of a unit across: the cones' end planes cross
/// outside both discs, leaving two residues and no crossing. Taken as an
/// intersection, the arrangement dropped both and one cone read as inside
/// the other: the union served it alone. With nothing but residues the
/// touch decides.
#[test]
fn two_cones_touching_beside_their_rims_stay_two() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"E"},"seed":1,"index":10094036,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.8510690658502063,0.43371110516437583,0.29593263153960114,-1.9493648339479086],[-0.237101361045832,-0.1854213777617072,0.9536256378994666,-0.1778721064304986],[0.46847026559118093,-0.88176731053382,-0.05497290542514888,-0.5678021791178549],[0.0,0.0,0.0,1.0]],"scene":[[0.0009377784076271108,-0.00003138424476110603,0.0003458130815471497,0.0017599586253250683],[-0.000036804792004844326,0.0009813128238367276,0.00018886648474270902,-0.0017935982736616274],[-0.00034527824355704896,-0.00018984248985504475,0.0009190988867210082,0.001090479154773499],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00042799530355298854,-0.0019611662695063277,0.0005351666438088197],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// SQ-X 13520: the trace round a tube's mouth dips a hundredth of a radian
/// across the ball's seam. Standing 3.3e-6 and 5.9e-6 off the curve, it
/// passed beside both seam crossings, the ball's face fell to the walk
/// without charts, and the union came out the tube less the ball's cap.
#[test]
fn a_record_dipping_across_a_balls_seam_is_cut_there() {
    passes(
        r#"{"cell":{"a":"S","b":"Q","config":"X"},"seed":1,"index":10107153,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[0.945999788061937,-0.30831475562672367,-0.10013197516080438,0.06996912128737187],[0.32391516131266346,0.9112178967627708,0.2544816553133518,-0.10198213103464615],[0.01278159843530996,-0.27317385687884926,0.9618797610197298,0.04087220786363285],[0.0,0.0,0.0,1.0]],"scene":[[0.9668100814546189,0.1121575097637508,-0.22956253919424108,-1.5980792784140507],[-0.0852007646442724,0.9885959062681343,0.12417312033575324,-0.2272442800966914],[0.24087153443639753,-0.1004929207132537,0.9653403942572667,-1.9546767053127048],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// FF-X 9439: as above on two frustums' rims; the two volumes summed 1.43
/// past their parts.
#[test]
fn two_frustums_crossing_at_a_rim_keep_their_common() {
    passes(
        r#"{"cell":{"a":"F","b":"F","config":"X"},"seed":1,"index":6054,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[-0.06866564837813594,0.8253042614124215,-0.5604979079597959,1.9515715166816838],[0.6075185330667618,0.4802322929236057,0.6326912175886008,-0.0000165713914353601],[0.7913319535525026,-0.29706871415185054,-0.5343630959927398,-0.6349161625330981],[0.0,0.0,0.0,1.0]],"scene":[[0.24739693233322782,0.8218663156630291,-0.5131573998790102,-0.6730622351534414],[-0.7677594655011003,0.48935945710582185,0.41360938683081167,-2.457541120291543],[0.5910500494929114,0.29165575756287315,0.75206167172304,1.526003853101746],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":9.999999999999999e-6},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// PT-X 1231, a thousand units across: a record's end exact on a box's
/// edge read off it, and the junction refinement dragged it 18.7 along the
/// record onto a torus patch's iso-line; all four booleans declined.
#[test]
fn a_box_edge_end_stays_on_its_edge_at_a_thousandfold_scale() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"X"},"seed":1,"index":10090000,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.8886882303507784,-0.025989248170252444,0.4577748226099235,-2.068545062240411],[-0.4429079949451174,-0.209586805332311,-0.8717258049663851,-1.0540618539617712],[0.11859906091406369,-0.9774445917852025,0.17474648133842696,0.9503221226106149],[0.0,0.0,0.0,1.0]],"scene":[[-698.2060869771578,-456.54600171749246,551.4290601916234,-1422.0734203481131],[-606.22770150561,786.754703037888,-116.21106304905105,-138.10351655080578],[-380.7837103071385,-415.43084329830015,-826.0877558717309,-1370.9038678740212],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// CS-V 7051: the ball's face runs through both poles and takes its flag
/// from its neighbours. One edge beside the tangent crossing, misread,
/// outvoted four: the general body was served inside out.
#[test]
fn a_ball_less_a_cone_crossing_it_keeps_its_outside_out() {
    passes(
        r#"{"cell":{"a":"C","b":"S","config":"V"},"seed":1,"index":12118,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.9562286417706805,0.1706783036523856,0.2376882439662183,-0.949127491420481],[0.2777002317688523,-0.7853687265311273,-0.5532436575889517,-5.972076289458521e-6],[0.09224622449144546,0.5950335117026767,-0.7983894751422107,0.6267768087537807],[0.0,0.0,0.0,1.0]],"scene":[[0.8067929274187651,0.18719714285006864,0.5603948625530308,2.897523298540671],[-0.5513250842220379,0.5795434950534464,0.6001416406556029,-1.7784305234244453],[-0.21242839681789774,-0.7931497759250815,0.5707780734886115,-1.2779499644493058],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":5e-7},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.6010853415666406,-1.1374355194701713,-0.6435315929774263],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// TB-V 16376: the ball's outer loop runs through both poles, and its
/// hole's winding tells its flag where a neighbour's normal had turned it.
#[test]
fn a_free_form_ball_cut_twice_by_a_torus_keeps_its_outside_out() {
    passes(
        r#"{"cell":{"a":"T","b":"B","config":"V"},"seed":1,"index":10105135,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.9882000326725007,-0.0704172447665067,0.13602245059387014,0.64356325087828],[0.0742227947848666,0.5566723413576671,0.8274097419668787,1.3742791674116814],[-0.13398385037157057,0.8277423004817784,-0.5448770612099043,0.15597138595779175],[0.0,0.0,0.0,1.0]],"scene":[[0.0007348845269730764,0.000678154866599575,7.121019791468959e-6,0.0020587529159101703],[-0.0006670732438262178,0.0007246897326874685,-0.0001727370218237335,-0.0007327176216431406],[-0.00012230298192082364,0.00012219152280202648,0.00098494223808739,0.0005991682683648704],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-10.0,"rung":{"offset":-10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.003961929824513961,6.948807224320592e-6,0.0002819164163140335],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// CQ-X 8041: the difference leaves a thin lump whose cone face was turned
/// over by a vote on a twentieth of a shared edge; the body, right, measured
/// 1.277 for 1.134.
#[test]
fn a_thin_lump_is_measured_the_right_way_out() {
    passes(
        r#"{"cell":{"a":"C","b":"Q","config":"X"},"seed":1,"index":10093028,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.0798326909232141,0.9256523251983022,-0.36985742430690105,-0.20369862208881112],[0.30450277435739426,0.3759518677970731,0.8751789836990727,0.26594789399923846],[0.9491600507125277,-0.042754718509990575,-0.3118769503771048,-1.4771270796536207],[0.0,0.0,0.0,1.0]],"scene":[[0.8777783934290323,0.3183728522004312,0.3579718131514119,-2.2708403666817807],[0.47256071020478596,-0.4526909285462145,-0.756146347199214,-1.5622065793914621],[-0.07868587674986668,0.8328923400978836,-0.5478128171249521,2.645001648319023],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// FQ-X3 10803: a plane's corner 7e-6 from a free-form face, inside the trim
/// test's band and off the face, condemned a good body as self-intersecting.
#[test]
fn a_corner_in_the_trim_band_is_not_on_the_face() {
    passes(
        r#"{"cell":{"a":"F","b":"Q","config":"X3"},"seed":1,"index":10101099,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.4757956289014248,-0.7485554753037413,0.4618259627945229,-0.05065282887869735],[-0.8309765037109145,-0.5546509682172311,-0.042899344238260584,-0.1915153028782246],[0.28826475642832705,-0.3633552034146176,-0.8859325179452661,-0.9295131642881563],[0.0,0.0,0.0,1.0]],"scene":[[-0.0006123952181961587,-0.0001461474716679604,0.0007769253588701696,0.0022052823951536986],[0.0005693800510675207,-0.0007633153804344482,0.00030521465796806176,0.002277757242014322],[0.0005484327252971203,0.0006292777975721662,0.0005506641438353302,0.0000477181869476917],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[0.8069922454568486,-0.5823167580876767,0.09833976318240661,0.5973267416428656],[0.4725422225503682,0.7365814867723545,0.4838920967027526,-0.5073184852440948],[-0.3542137259899337,-0.3440274794176856,0.8695848030674421,-0.1713418440312955],[0.0,0.0,0.0,1.0]]}}"#,
    );
}
