//! Pinned scenes of a served face whose outer loop passes through a
//! vertex twice: whether its runs are pieces (`split_face_at_pinch`).

use super::passes;

/// Failed at the first build of audit G3 (2026-12-06, tier scene 1842):
/// three bodies round a tube; a sub-tolerance merge left two slits in
/// the tube's face (edges whose both fins its outer loop holds), and the
/// split parted the loop at a slit's end into runs each holding one fin
/// of the other slit, read as two pieces by their windings (one a run
/// 6.5e-8 wide); the union declined contacts there. Runs sharing an
/// edge are one region connected across it, and a run no wider than
/// the linear tolerance bounds no area: the face is kept.
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn runs_joined_by_a_slit_are_one_piece() {
    passes(
        r#"{"cell":{"a":"P","b":"Q","config":"X3"},"seed":1,"index":10099081,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.9734255740707407,0.0017697388771056623,0.22899676803255486,0.2352994239460856],[-0.04351417642426593,0.9831812366189147,0.1773729754235961,0.41197551310741115],[-0.22483142172562698,-0.1826239961911047,0.957130768401071,0.42125371008941487],[0.0,0.0,0.0,1.0]],"scene":[[-0.45845302943982413,-0.8885863776998317,-0.01533196542325499,0.825633702490149],[0.08900404184230704,-0.06307168678428898,0.9940323147976214,1.9942592063542515],[-0.8842505868435603,0.45435251918799435,0.10800318501943695,0.5062178000813162],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.4837260033820656,-0.8745711597617908,-0.03368145134833189,0.18120740178930306],[0.3136839793328069,0.13731509336265593,0.9395461277897643,-0.6499246215479149],[-0.8170749749943079,-0.4650482250774872,0.34076184292013934,-0.39870489117316765],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at w40 (2026-12-06, tier scene 11037, 803 s): a frustum and a
/// NURBS ball crossing tangentially, the ball's seam steered through the
/// crossing; the ball face's loop passed the crossing twice, once where
/// its seam ends there, and the split parted a cap holding both seam
/// fins (a run with no sector at the vertex) from a crossing triangle.
/// The general A - B then read the triangle against the cap's plane as
/// self-intersecting and the cap would not mesh. A run turning at the
/// vertex along one edge leaves the face connected: no split.
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_seam_ending_at_a_tangent_crossing_is_not_a_pinch() {
    passes(
        r#"{"cell":{"a":"F","b":"B","config":"V"},"seed":1,"index":13119,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.6777486095334149,0.6146810235750222,0.40351463608187316,-0.021109261726055317],[0.5133023339536562,0.78845270051146,-0.3389145216922932,0.020769027059275635],[-0.5264765296129094,-0.022573841342348668,-0.849889925492589,0.48718363606639836],[0.0,0.0,0.0,1.0]],"scene":[[0.9379591667244472,-0.11514556223424144,0.3270689545880821,0.06749380579383679],[0.06131448613228316,0.9834661645468957,0.17039611785998007,-1.4224340629529595],[-0.34128160710462346,-0.13977053584063628,0.9295111951788998,-1.5825364042057628],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":5e-7}},"aligned":true,"shift":0.0,"contact":[-0.4243005510246424,-0.8373393782901939,-0.861555593811516],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
