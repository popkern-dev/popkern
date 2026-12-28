//! Junction identity, mesh winding and chart reach at a millimetre
//! (generated corpus E, V and X cells the cone window exposed).

use super::passes;

/// Failed with the apex window alone (the cone window batch before its
/// junction and orientation fixes; generated corpus CC-E 10): two cones a
/// millimetre across touching beside one's rim. A disc piece's end sat on
/// its rim crossing and the shallow-crossing pin skipped it and moved it
/// onto the next crossing 1.2e-4 along, both ends on one point
/// (`clip_junction_pins`: the nearest junction decides); then the union's
/// mesh voted the cones' shared edge `same` past its lens and turned three
/// faces inside out, the volume read 7.18e-9 for 6.13e-9
/// (`tessellate_orientation_parity`: strongest votes first).
#[test]
fn two_cones_touching_beside_a_rim_keep_their_junctions_and_winding() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"E"},"seed":1,"index":10093049,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[-0.6730817507392207,0.42673480211111076,0.604035069750935,-0.9673519052853453],[0.3454676777660996,-0.5407398768747742,0.766976185534044,1.4709385207548433],[0.6539212800029712,0.7249122665706833,0.216539061914082,0.2771311823621154],[0.0,0.0,0.0,1.0]],"scene":[[0.000967015654731822,0.00022820653771181746,0.00011314813144356496,0.0013518007030481449],[-0.00024499123838479944,0.000711713784057529,0.0006583637161153365,0.0023400940836439876],[0.00006971381942102854,-0.0006643683208342327,0.0007441469731535796,0.0015333046998847238],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-2.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00044587583105720437,0.0020251547571536656,0.0008917677278164682],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed with the apex window and the junction fix alone (generated
/// corpus YC-V 977): the union and common's volumes missed the operands'
/// sum by 7.5e-4, a weak orientation vote beside the tangency winning
/// over the cycle the stronger votes closed
/// (`tessellate_orientation_parity`).
#[test]
fn a_cylinder_crossing_a_cone_at_their_tangency_meshes_one_winding() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"V"},"seed":1,"index":5046,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.7973302720353294,-0.3092448129286077,0.5182972920755211,1.1044708946580606],[-0.5961447678985267,-0.2694797028848243,0.7563015968780702,1.23838946314861],[-0.09421174556964564,-0.9120023768663419,-0.3992190020363048,-1.119517007265777],[0.0,0.0,0.0,1.0]],"scene":[[0.13733255819496185,-0.9435604660717679,-0.301385824693292,0.12196302187974206],[0.8664622480944743,-0.03300477723659353,0.4981504364212007,-1.222928313246795],[-0.47998222996971185,-0.3295517130072171,0.8130268921550576,-2.0031997480746293],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":10.0,"rung":{"offset":10.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.8596629820394848,-1.8955562281706575,-2.387326607634134],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed with the apex window, junction and orientation fixes alone
/// (generated corpus YF-X3 1111): the common's shell open 1.4e-6 at an
/// edge; closed by the overwrap slack and the exact-rim guard
/// (`chart_branches`, `exact_rims`).
#[test]
fn three_bodies_round_a_frustum_close_their_shells() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"X3"},"seed":1,"index":10117244,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.4725205717981832,-0.6027669788663262,0.6429590021267917,0.3155024756559207],[0.8434122871047055,-0.0976137871893612,0.5283249591978025,-0.049872763739010895],[-0.2556951763102459,0.7919239343137141,0.5545055987749449,-0.7935316153932199],[0.0,0.0,0.0,1.0]],"scene":[[0.0009465966901826667,0.0002644322153627008,-0.0001844730593165159,-0.00013509005543094866],[-0.00020906556353906557,0.0009389711955306709,0.0002731751894037884,-0.0020910151277935152],[0.0002454512095657984,-0.0002200197660258663,0.0009441106959888812,-0.0028308454157583637],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.5044196035183867,-0.7237478308590624,-0.4709033243810836,0.7845573561977096],[-0.8024532131581461,-0.19157719004670826,-0.5651256682773971,0.7050596360952348],[0.3187941409099625,0.6629383512670011,-0.6774090626356201,-0.34345985186912653],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed with the apex window, junction and orientation fixes alone
/// (generated corpus YF-X 1121): a millimetre cylinder's wall spanned its
/// period by 6.2e-4 rad, two runs reading one junction 5.6e-7 apart in
/// space, and the chart walk declined it on a relative margin; the 3D
/// walk's loops did not close (`chart_branches`: the bounds' reach is
/// the slack). Served, its frustum rim promoted to a circle 1.5e-6 off a
/// seam hit's vertex left the loop open (`exact_rims`: a vertex the
/// circle passes off its tolerance keeps the fit).
#[test]
fn a_cylinder_wall_spanning_its_period_by_a_junctions_slop_walks_its_chart() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"X"},"seed":1,"index":10106144,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.5465478800088641,0.5800071131499173,0.6040506299585453,1.765317359307774],[0.364175158588279,-0.4849216377568426,0.7951273225731985,-0.7629984703015329],[0.7540967237198541,0.6545553864500089,0.053808710672727744,-1.2702362383859271],[0.0,0.0,0.0,1.0]],"scene":[[0.00030738662621504053,0.0006270106274807048,0.0007158010443205489,0.001079033053354661],[0.0009282470622775168,-0.000363144883438056,-0.00008051822778676348,0.0006302415942564732],[0.0002094537022764117,0.0006891904429539153,-0.0006936466535230243,-0.0017367456848948284],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 4b053d98 (generated corpus PF-X 417): the operand edges
/// were split at their edge-face hits' own places while the vertex table
/// put the records ending there at the vertex it decided, so the edge
/// and the record met at two nodes and the walk found no loop successor.
/// A vertex sits at its member on the most operand edges
/// (`tolerance_zone::anchor`), and a hit splits its edge there where
/// the edge holds it within the snap.
#[test]
fn an_operand_edge_meets_the_vertex_the_table_decided_for_its_hit() {
    passes(
        r#"{"cell":{"a":"P","b":"F","config":"X"},"seed":1,"index":10111189,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.18615989808101638,0.8821472573357654,0.43262074467303674,0.18019623654700245],[0.08347294576829545,0.4245257045008848,-0.9015598668656403,0.4121921775927655],[-0.9789671902935404,0.2039464208879741,0.005394231711417535,-0.1351056617025791],[0.0,0.0,0.0,1.0]],"scene":[[0.0006283256725071333,0.00031458425846192707,-0.0007115079715621033,0.002606783514215941],[-0.0005943591261286966,-0.0003959847745786655,-0.0006999523465846913,-0.001589864890177313],[-0.0005019403136389739,0.0008626892851020251,-0.00006183137483645052,0.0024195628224099393],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A frustum touching a ball beside its rim: one curve runs 4.4e-4 out from the
/// touch and back along itself, and a rim passes its far end. Cut there it was
/// two edges on one line, and the ball less the frustum failed to close where
/// it touches itself.
#[test]
fn a_curve_out_and_back_is_not_cut_at_its_far_end() {
    passes(
        r#"{"cell":{"a":"F","b":"S","config":"V"},"seed":1,"index":17155,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.2697230278771009,-0.5237887472419008,0.8080190817645143,0.39939210495288024],[-0.1364633807325385,0.851441533679351,0.5063843011437076,0.2502984141077341],[-0.9532194049387869,0.026318491379923592,-0.30113137176260796,-0.3065504999658535],[0.0,0.0,0.0,1.0]],"scene":[[0.93702112079293,0.3001103853409011,0.17867617579995737,0.46470896939283257],[-0.3126738595151208,0.4927908330027998,0.8120297115773075,-2.236556534722782],[0.1556485681395109,-0.8167563599501032,0.5555920911218748,2.134242342135476],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-8}},"aligned":true,"shift":0.0,"contact":[-0.3381242948816513,-2.140333830963319,2.458841811984838],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A frustum's rim passes 1.9e-10 from the edge between a block's wall and its
/// dome, away from the touch the scene was made for: the differences pinch
/// there and decline, which the judge reads from the two edges.
#[test]
fn a_rim_meeting_an_edge_away_from_the_touch_pinches_the_differences() {
    passes(
        r#"{"cell":{"a":"F","b":"W","config":"V"},"seed":1,"index":10115225,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.6588497511195431,0.5147293474786937,0.548607969586548,-0.7407215893419707],[-0.43285969649854306,0.3370515301325966,-0.8360793916742982,-0.24817104662230371],[-0.6152637553089777,-0.7883209783327053,0.0007392723861980553,0.22549879895829317],[0.0,0.0,0.0,1.0]],"scene":[[-0.0002527510977842252,-0.0004885841244789787,-0.0008351062422685985,-0.00007214683243265174],[-0.0005853692489063301,0.0007644586102878435,-0.00027008494143809314,-0.0027225533935480595],[0.0007703633720548428,0.00042058124835029097,-0.0004792198749346722,-0.00040432167404386247],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-2.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0006593169309774891,-0.0033862429218508875,-0.0005167024907090933],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A frustum touching a ball beside its rim: one curve runs 4.4e-4 out from the
/// touch and back along itself, and a rim passes its far end. Cut there it was
/// two edges on one line, and the ball less the frustum failed to close where
/// it touches itself.
#[test]
fn a_curve_out_and_back_is_not_cut_at_its_far_end() {
    passes(
        r#"{"cell":{"a":"F","b":"S","config":"V"},"seed":1,"index":17155,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.2697230278771009,-0.5237887472419008,0.8080190817645143,0.39939210495288024],[-0.1364633807325385,0.851441533679351,0.5063843011437076,0.2502984141077341],[-0.9532194049387869,0.026318491379923592,-0.30113137176260796,-0.3065504999658535],[0.0,0.0,0.0,1.0]],"scene":[[0.93702112079293,0.3001103853409011,0.17867617579995737,0.46470896939283257],[-0.3126738595151208,0.4927908330027998,0.8120297115773075,-2.236556534722782],[0.1556485681395109,-0.8167563599501032,0.5555920911218748,2.134242342135476],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-8}},"aligned":true,"shift":0.0,"contact":[-0.3381242948816513,-2.140333830963319,2.458841811984838],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
