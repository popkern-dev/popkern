//! Scenes around a rational ball's chart poles that served a wrong body
//! (PK-1428).

use popkern_bool::{BoolError, BoolOperation, boolean};

use super::generated_corpus::scene::{Scene, place};
use super::passes;

/// QB-X 4629: the ball's piece left by a tube runs up past the point of
/// its boundary farthest from its pole, where its side was read, and was
/// turned inside out (`winding_singular_witness`).
#[test]
fn a_ball_cut_by_a_tube_keeps_its_outside_out() {
    passes(
        r#"{"cell":{"a":"Q","b":"B","config":"X"},"seed":1,"index":1009,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.8073789219361387,0.13113861542151845,0.5752755339474865,-0.1567942526776538],[0.19605021385419397,0.8599695669471366,-0.47118643610834066,-0.025246559939852642],[-0.5565101886407503,0.4932088882715737,0.6686115482617355,-0.5850365179469488],[0.0,0.0,0.0,1.0]],"scene":[[0.0009999371763708285,-0.000011187235180798406,6.993429373367552e-7,0.000762318927417228],[0.000011184881926581577,0.000999932058295014,3.2828661540386545e-6,0.0008177801826560911],[-7.360216185175173e-7,-3.2748378442924775e-6,0.0009999943668387691,0.0018217239183708003],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// SW-X3 11744: the lens two balls keep crosses its chart's cut with no
/// seam edge there; drawn as stored it wound backward and took the hole
/// of the piece round it (`chart_orbit_polyline`).
#[test]
fn a_lens_across_its_charts_cut_is_a_region() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"X3"},"seed":1,"index":10091,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.34958491675010245,-0.01792250659967587,0.9367332436387688,8.82211740471273e-9],[0.838580861435397,0.45186050641202885,-0.30430941750023555,-3.667675683721374e-8],[-0.41781877030010484,0.8919085527688643,0.172993088540146,0.43381290234952563],[0.0,0.0,0.0,1.0]],"scene":[[0.5194497153611302,-0.20311920324858143,-0.8300087845817672,1.8462776101352105],[0.03139276994029755,0.9752179301172699,-0.21900795139278195,-0.270070260047806],[0.8539241694709878,0.08770734319000341,0.5129531506325257,-1.4972837021830083],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":1e-7},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[-0.7696152821062264,-0.07274920353337988,0.6343499593550964,0.7731389002650484],[0.5475112531296602,0.4359672736165031,0.7142576314130517,-0.37175752120021105],[-0.32851749610171876,0.8970173296657385,-0.2956960686827017,-0.6376614103379044],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// SR-V 13049: the ball crosses the revolved body at its pole. Beside the
/// pole its curvature was read along the pole's normal, half its own, the
/// crossing was typed a touch, and the arms turned back 1.6e-4 past it;
/// before, they were joined 2.4e-4 past it and a body was served with its
/// pinch unsaid (PK-1409).
#[test]
fn a_ball_crossing_a_revolved_body_at_its_pole_is_followed_through() {
    passes(
        r#"{"cell":{"a":"S","b":"R","config":"V"},"seed":1,"index":10094,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.0061387132623388465,-0.6706443578735601,-0.7417536393249736,-0.31032014770814526],[-0.2706138078527897,0.715203842387918,-0.6444002101434883,-0.26959151162001604],[0.9626684180957098,0.19677298871013416,-0.18587605471169555,-0.4723416552661075],[0.0,0.0,0.0,1.0]],"scene":[[-0.3392636953245082,-0.1790972545817769,-0.9234848772102495,2.153176932783662],[-0.9405591140021394,0.048125190698171005,0.3362030920259,-0.6077712846089618],[-0.01577016494112299,0.9826536212834791,-0.18477868512410955,-0.564051436969879],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.4460557608780116,-1.0784556134452217,-0.30536127779612565],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// BB-V 15045: the balls cross at one's pole. The arms were traced to 1e-5
/// from it, each a different way round, and missed each other there: one
/// ball was cut, the other not, and the union was served as one ball alone.
#[test]
fn balls_crossing_at_a_pole_are_both_cut() {
    passes(
        r#"{"cell":{"a":"B","b":"B","config":"V"},"seed":1,"index":10097,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.4933794006632453,-0.7963811704604019,-0.3497910781270688,0.08762125414999608],[0.17025794937556926,0.48278658333323116,-0.8590281401839238,-0.09544341344200169],[0.8529882752275103,0.36427207728502237,0.37378718013710915,-0.07092897495544515],[0.0,0.0,0.0,1.0]],"scene":[[0.9889498659432127,0.044806977311281804,-0.14131701042382702,-2.903398550631218],[-0.07682794003072146,0.9701416551365368,-0.23004920473580553,0.8602576307086442],[0.1267897088944431,0.2383642249859802,0.9628638875590336,-1.2296363845028417],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-3.0510748265241174,0.6198562117597275,-0.22344362200365198],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// BB-V 15059: two lobes meet at a ball's pole. The rest of the ball, its
/// loop twice through the pole, closes for either flag, the wrong one going
/// more than once round it, and was turned inside out in the difference.
#[test]
fn a_ball_less_two_lobes_at_its_pole_keeps_its_side() {
    passes(
        r#"{"cell":{"a":"B","b":"B","config":"V"},"seed":1,"index":24218,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.9046486220800262,-0.39993822171557114,0.14717435027781345,0.03776726284476964],[0.0019050993383826521,-0.34155261620993527,-0.9398607242334684,-0.903704960874424],[0.4261540110866265,0.8505240908822838,-0.3082231815805618,-0.11137072647529395],[0.0,0.0,0.0,1.0]],"scene":[[0.9028696208620873,-0.2046525570196856,0.3780790639927787,1.86863808284098],[-0.38330142202775525,-0.7814616264954246,0.49233905612557916,1.4966153180392894],[0.1946958335349063,-0.5894362198070542,-0.7840015785594556,0.8188628432471585],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-7}},"aligned":true,"shift":0.0,"contact":[2.2052246084635345,2.536139133021704,2.0767888235427794],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Scene 18922: a curve that cuts one body and not the other is no cut, and
/// the boolean says so. It had gone on to the cellular classifier, which
/// failed here on an edge of the wrong count of faces and had served other
/// such unions (15045) as one body alone.
#[test]
fn a_curve_that_cuts_one_body_only_is_declined() {
    let scene: Scene = serde_json::from_str(
        r#"{"cell":{"a":"F","b":"T","config":"V"},"seed":1,"index":18162,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.09823046237800842,-0.24311181168817309,0.9650116182091787,1.2695714531646578],[-0.6954375904670882,-0.7103971650650331,-0.10817775017486256,-0.14118857118703443],[0.711840806659982,-0.6604790041214472,-0.23885173453087583,-1.5658182114624342],[0.0,0.0,0.0,1.0]],"scene":[[0.8861166106897542,-0.39026038273798636,0.2499883715793654,0.32276946006091034],[0.46344602492937037,0.7416042222357709,-0.4850164528541715,-0.8209934619372659],[0.0038902746519872966,0.5456372524189287,0.8380124429481071,0.5119652703579507],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.001}},"aligned":false,"shift":0.0,"contact":[1.3630189664680707,-0.47927478008817354,-0.5934487116240694],"curve":[],"curve_closed":false,"third":null}"#,
    )
    .expect("a scene descriptor");
    let p = place(&scene);
    match boolean(BoolOperation::Union, p.a, p.b) {
        Err(BoolError::HalfCutCurves { curves, .. }) => assert!(curves > 0),
        Err(e) => panic!("declined otherwise: {e}"),
        Ok(body) => panic!("served {} faces", body.faces.len()),
    }
}

/// BB-V 20180: a ball cut in two places that meet at its pole. A
/// difference turns the ball's face over, and each use of the seam kept the
/// pcurve of the other, a period away: beside the two rims at the pole the
/// face's outline crossed itself, no check said so, and the mesher declined
/// it (`cellular/assemble.rs`).
#[test]
fn a_ball_turned_over_keeps_its_seams_sides() {
    passes(
        r#"{"cell":{"a":"B","b":"B","config":"V"},"seed":1,"index":20180,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.6817061589390182,0.3940851147043418,0.6164200152761719,0.198301922640008],[0.7157002552682524,-0.5340397569810189,-0.4500829729867733,-0.30252772111719606],[0.15182179512035904,0.7479962970042835,-0.6461050086435731,-0.13939467030549496],[0.0,0.0,0.0,1.0]],"scene":[[0.2910329943341238,-0.4120867651798691,-0.8634143235854415,2.8711178795723287],[-0.35197200835137044,0.7930673131098191,-0.49715183014233705,0.27975449300673993],[0.8896153671930453,0.4485852592767218,0.08576574848749066,2.800891083445462],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":1e-8}},"aligned":true,"shift":0.0,"contact":[3.8797403165658584,-0.15397951692906442,3.052301526920525],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// YC-X3 999: a cone two kilometres long, cut by a rod near its tip. Its seam's
/// copies lay on one chart line to rounding only, the chart walk turned the face
/// over, and the common kept everything but the tip (`chart_ring_sigma.rs`).
#[test]
fn a_cones_tip_is_kept_where_a_rod_crosses_it() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"X3"},"seed":1,"index":10117243,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.9141053732385022,-0.35516014541681235,-0.19563393806803417,0.10999085961134997],[0.35731740703540776,0.9336381002609153,-0.025380472231260828,-0.25442513605324746],[0.19166543049280296,-0.046702985436669356,0.9803485063513439,-0.8246521394473427],[0.0,0.0,0.0,1.0]],"scene":[[162.04369312956092,-925.8856676264165,341.2881070311675,232.17490134958484],[982.2394954473269,118.18999913906184,-145.72816367088805,2593.4842803543424],[94.59077703620616,358.8409878866872,928.593414962756,598.9148786042846],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.05524930527848659,-0.4746875466370643,-0.8784186059811856,-0.10520647226348734],[-0.6787928532576617,-0.6273334514985103,0.38169752815192376,-0.28234365550763435],[-0.7322484391465556,0.6173527951654961,-0.28755477681440444,0.25373121753913563],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// SL-X3 665: a ball taken from the union it lies in. Its two halves merged
/// into one whole ball bounded by its seam, and the clean-up took the seam for
/// an empty slit: the void was lost (`postprocess/slit_retire.rs`).
#[test]
fn the_void_of_a_ball_in_two_bodies_is_kept_665() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X3"},"seed":1,"index":11099,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.8426457664265466,0.5321844968460353,-0.0820230067734048,1.551573792793034],[-0.48618811850748644,0.8174287106564637,0.3089197572455696,0.0012109014450905674],[0.23145026624648346,-0.2204313142710072,0.9475446216106069,0.6830308995720384],[0.0,0.0,0.0,1.0]],"scene":[[0.5675792405535389,-0.8106764375450433,0.14372723924832775,1.3554485527100049],[-0.5058123224307229,-0.4810833852638542,-0.7160395735574316,1.909583079229721],[0.6496211974450239,0.33371018868525404,-0.683103074065507,0.7899757766815396],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":0.001},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.16754902268703714,-0.48433209141547223,-0.8586907186069577,0.6150641470763284],[0.9640012059535141,-0.26290049150740474,-0.03981213992409238,-0.3717457358544627],[-0.20646791498145473,-0.8344493734135582,0.5109454406225103,0.06872528697306413],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// SL-X3 666: a ball taken from the union it lies in. Its two halves merged
/// into one whole ball bounded by its seam, and the clean-up took the seam for
/// an empty slit: the void was lost (`postprocess/slit_retire.rs`).
#[test]
fn the_void_of_a_ball_in_two_bodies_is_kept_666() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X3"},"seed":1,"index":2018,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.4341587492494953,-0.8428810418275026,0.31789578446072203,-0.4691641086350538],[0.6809935518429147,-0.07608119509439804,0.7283264612118524,0.4239841385002845],[-0.5897066752195412,0.5326942848208457,0.607027870958758,-0.37722841363664966],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.07356745869840664,-0.22792017946511145,0.9708966066545137,0.14833679594625315],[-0.8120656018784501,0.5788111146464954,0.0743448169509629,-0.5599086929956767],[-0.5789104311259634,-0.7829623779941619,-0.22766780048851487,-0.5731680729427554],[0.0,0.0,0.0,1.0]]}}"#,
    );
}
