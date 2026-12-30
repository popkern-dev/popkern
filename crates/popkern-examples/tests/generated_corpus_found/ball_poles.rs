//! Scenes around a rational ball's chart poles that served a wrong body
//! (PK-1428).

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

/// FT-V 18922: a frustum and a torus touch where they cross. Followed point
/// by point the curve lost an arm there and cut one body only; solved from
/// the frustum's rulings both arms run to the touch, and each operation that
/// must pinch there says so.
#[test]
fn a_frustum_crossing_a_torus_at_a_touch_keeps_both_arms() {
    passes(
        r#"{"cell":{"a":"F","b":"T","config":"V"},"seed":1,"index":18162,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.09823046237800842,-0.24311181168817309,0.9650116182091787,1.2695714531646578],[-0.6954375904670882,-0.7103971650650331,-0.10817775017486256,-0.14118857118703443],[0.711840806659982,-0.6604790041214472,-0.23885173453087583,-1.5658182114624342],[0.0,0.0,0.0,1.0]],"scene":[[0.8861166106897542,-0.39026038273798636,0.2499883715793654,0.32276946006091034],[0.46344602492937037,0.7416042222357709,-0.4850164528541715,-0.8209934619372659],[0.0038902746519872966,0.5456372524189287,0.8380124429481071,0.5119652703579507],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.001}},"aligned":false,"shift":0.0,"contact":[1.3630189664680707,-0.47927478008817354,-0.5934487116240694],"curve":[],"curve_closed":false,"third":null}"#,
    );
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
/// an empty slit: the void was lost.
#[test]
fn the_void_of_a_ball_in_two_bodies_is_kept_665() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X3"},"seed":1,"index":11099,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.8426457664265466,0.5321844968460353,-0.0820230067734048,1.551573792793034],[-0.48618811850748644,0.8174287106564637,0.3089197572455696,0.0012109014450905674],[0.23145026624648346,-0.2204313142710072,0.9475446216106069,0.6830308995720384],[0.0,0.0,0.0,1.0]],"scene":[[0.5675792405535389,-0.8106764375450433,0.14372723924832775,1.3554485527100049],[-0.5058123224307229,-0.4810833852638542,-0.7160395735574316,1.909583079229721],[0.6496211974450239,0.33371018868525404,-0.683103074065507,0.7899757766815396],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":0.001},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.16754902268703714,-0.48433209141547223,-0.8586907186069577,0.6150641470763284],[0.9640012059535141,-0.26290049150740474,-0.03981213992409238,-0.3717457358544627],[-0.20646791498145473,-0.8344493734135582,0.5109454406225103,0.06872528697306413],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// SL-X3 666: a ball taken from the union it lies in. Its two halves merged
/// into one whole ball bounded by its seam, and the clean-up took the seam for
/// an empty slit: the void was lost.
#[test]
fn the_void_of_a_ball_in_two_bodies_is_kept_666() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X3"},"seed":1,"index":2018,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.4341587492494953,-0.8428810418275026,0.31789578446072203,-0.4691641086350538],[0.6809935518429147,-0.07608119509439804,0.7283264612118524,0.4239841385002845],[-0.5897066752195412,0.5326942848208457,0.607027870958758,-0.37722841363664966],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.07356745869840664,-0.22792017946511145,0.9708966066545137,0.14833679594625315],[-0.8120656018784501,0.5788111146464954,0.0743448169509629,-0.5599086929956767],[-0.5789104311259634,-0.7829623779941619,-0.22766780048851487,-0.5731680729427554],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// A lattice's strut rests on a ball a hair from the ball's pole. Moved onto
/// the pole the touch was no touch, and a curve four steps long was followed
/// across it that ended in nothing.
#[test]
fn a_strut_resting_beside_a_pole_touches_in_a_point() {
    passes(
        r#"{"cell":{"a":"B","b":"L","config":"E"},"seed":1,"index":16144,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.6889567260905182,-0.3500509787394597,-0.6346675837461538,0.08339703632901437],[-0.5658214971026134,0.2874873480255075,-0.7727852600443529,-0.559442123622343],[0.452973137162892,0.8915241651289142,-2.6764497164787878e-8,2.1250681335386385],[0.0,0.0,0.0,1.0]],"scene":[[-0.12507110108620123,0.8261383923479941,-0.5494111177995556,2.3256729696929472],[-0.2642063542272337,-0.5614968370906351,-0.7841659928377196,-1.1233082883783811],[-0.9563222375638031,0.047081404247161895,0.28849804040075666,-2.2839606395698944],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":1e-7},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[1.751538400109955,-1.9427617527235679,-1.9824800999285674],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Four arms leave a crossing on a ball's seam, near its pole. One set out
/// from a seed 1.2e-5 beside its curve, from which no step held.
#[test]
fn every_arm_beside_a_pole_sets_out_from_its_curve() {
    passes(
        r#"{"cell":{"a":"B","b":"G","config":"V"},"seed":1,"index":19171,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.8577760780487294,0.5138728541571729,0.012445468560938961,0.13220093627369908],[-0.5139221941915317,0.8568747833248076,0.0406150713335049,-0.7198039082096548],[0.01020677445141506,-0.041234639108702675,0.9990973557631272,-0.6870903835203249],[0.0,0.0,0.0,1.0]],"scene":[[0.455729569472358,0.888562739193707,0.05260055156665143,-0.556392464775433],[0.8855362223609975,-0.446602976676722,-0.12795069405871012,2.281276952875901],[-0.09020065629003947,0.10489060844550269,-0.9903846736822912,2.3684051981093317],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":{"Seam":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.6214741235731136,2.468963526618043,3.7188647066136555],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Two loops leave a crossing at a ball's pole. The second was followed twice:
/// the way its trace came in was remembered with a bend read off the pole.
#[test]
fn a_loop_through_a_pole_is_followed_once() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":14133,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[-0.3152730218780032,0.9479766890028269,-0.04408082103533873,-0.25497205819919727],[0.8885504483617815,0.2785586855958408,-0.3645314244275721,-0.42995474822380947],[-0.33328819719874464,-0.15409495704387932,-0.9301471506281442,-0.057539056588245874],[0.0,0.0,0.0,1.0]],"scene":[[0.5816745622889873,0.770350323122414,0.2611801739242615,0.565518570291303],[0.47165594297760843,-0.5810200697032173,0.663292054871737,2.614863471482538],[0.6627181716535454,-0.2626329344679772,-0.7013049028011433,-1.9576084082695935],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":1e-8},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.19986633582513336,1.6862545904116875,-0.9757815450058916],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A march setting out beside a crossing stepped over it, turned round on the
/// arm across and came back: a loop two zones long, bounding nothing.
#[test]
fn no_arm_goes_over_its_crossing_and_back() {
    passes(
        r#"{"cell":{"a":"S","b":"R","config":"V"},"seed":1,"index":13118,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[-0.16406843934286952,-0.8073038133263788,0.5668704439290186,0.3615861486961612],[0.2338829676407429,0.5264365337642273,0.817412584540919,0.5213979150872134],[-0.9583216081562361,0.2666929487387942,0.10244299114069516,-0.22217617247475396],[0.0,0.0,0.0,1.0]],"scene":[[0.9253330593193444,0.18494969704301062,-0.33098691650033735,1.793259275705342],[-0.2911645605395153,0.9057818777784988,-0.30786748541196696,-1.295038723028784],[0.242861952591454,0.38125162222835896,0.8920007133022434,-2.606926700440644],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":5e-9},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[2.2566409589098333,-0.8640242481891911,-3.855727700660183],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A ball touching a sheet beside its pole leaves two loops through one place,
/// each followed once; the results' vertices stand beside each other, and the
/// measuring mesh is sized by the body, not by them.
#[test]
fn a_body_with_its_vertices_at_one_place_is_measured_by_its_extent() {
    passes(
        r#"{"cell":{"a":"S","b":"B","config":"V"},"seed":1,"index":28253,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.2519410745911205,-0.44708906422004513,-0.8582756338081114,-0.30473785093778805],[0.40585215378904704,-0.8539365933054847,0.32569360429491834,0.11571063600185899],[-0.8785270196178734,-0.2662774178721645,0.39659376259929946,0.14060892836611044],[0.0,0.0,0.0,1.0]],"scene":[[0.3040068678342707,-0.31269813797463186,0.8998887146846517,2.820544676251984],[0.7893027292094403,0.6116143646157646,-0.054120889295942776,-0.14144960477608137],[-0.5334613631483776,0.7267377405246358,0.43274846103137327,-2.1067500858820276],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":0.001}},"aligned":true,"shift":0.0,"contact":[2.811113536562933,-0.8409696998279196,-0.8940742469939789],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A rod crossing a ball beside its pole, touching it at one place. The loop
/// round the ball's removed part was given as a hole to a lobe inside it, and
/// the rest of the ball was left out.
#[test]
fn a_loop_beside_a_pole_is_a_hole_of_the_region_round_it() {
    passes(
        r#"{"cell":{"a":"Y","b":"B","config":"V"},"seed":1,"index":23214,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.41132566736344767,-0.34708651703690707,-0.8428179786046351,-0.02944204050495114],[0.6431123617555236,-0.5447470628810213,0.5381980375658513,0.018925413990121986],[-0.6459239007230242,-0.7634013277259148,-0.0008528194787100355,0.7873410811695624],[0.0,0.0,0.0,1.0]],"scene":[[-0.9106378846824231,0.05033630929164293,0.4101279055953374,0.2837287911796489],[0.3923007542511985,0.417024996267522,0.8198721063080596,-0.9502420377888123],[-0.1297642523773889,0.9075000873030092,-0.39950573256208466,1.3793945105195222],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":0.001}},"aligned":true,"shift":0.0,"contact":[1.2425619300134905,-0.3896571510032135,1.5427475594885727],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A ball's seam between two arms of a crossing the surfaces stand half a
/// resolution apart at, beside one of them: that arm crossed it three times
/// on its way in.
#[test]
fn an_arm_beside_a_seam_comes_in_on_its_own_side() {
    passes(
        r#"{"cell":{"a":"B","b":"G","config":"V"},"seed":1,"index":19171,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.8577760780487294,0.5138728541571729,0.012445468560938961,0.13220093627369908],[-0.5139221941915317,0.8568747833248076,0.0406150713335049,-0.7198039082096548],[0.01020677445141506,-0.041234639108702675,0.9990973557631272,-0.6870903835203249],[0.0,0.0,0.0,1.0]],"scene":[[0.455729569472358,0.888562739193707,0.05260055156665143,-0.556392464775433],[0.8855362223609975,-0.446602976676722,-0.12795069405871012,2.281276952875901],[-0.09020065629003947,0.10489060844550269,-0.9903846736822912,2.3684051981093317],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":{"Seam":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.6214741235731136,2.468963526618043,3.7188647066136555],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A ring's edge touching a ball beside the pole four arms of a crossing end
/// on, 7e-8 from it and within rounding of the ball all the way between: two
/// of the arms were moved off the pole onto the edge's own touch, and the
/// ball's regions could not be walked there.
#[test]
fn arms_that_end_on_a_pole_stay_on_it() {
    passes(
        r#"{"cell":{"a":"S","b":"T","config":"V"},"seed":1,"index":24216,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.7344547532677673,-0.6773558900828286,-0.042014444807496,1.0282365784841025],[0.6762503212931171,-0.7356554887786005,0.038684684060677425,-0.9467504692705127],[-0.05711145553511317,-1.3171299473583074e-7,0.9983678087992639,-0.8200439622508476],[0.0,0.0,0.0,1.0]],"scene":[[0.9455663112016222,-0.31132041354353795,0.09478370762761643,2.288736476095406],[0.3195129331079624,0.8328393206185425,-0.45198468072313175,1.9065171315417286],[0.061772459051778694,0.4576661077059619,0.88697570268862,2.2093641205899823],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":0.0},"steer_b":{"Seam":0.0}},"aligned":true,"shift":0.0,"contact":[2.156039285416743,2.539295684554113,0.9675981368259143],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A small ball resting on its own pole inside a larger one lies inside it,
/// whichever is asked about first: the touch's side was taken from the sign
/// of a normal that is rounding there, contradicted the probes, and the small
/// one less the large was declined.
#[test]
fn a_ball_resting_on_its_pole_inside_another_leaves_nothing() {
    passes(
        r#"{"cell":{"a":"B","b":"B","config":"I"},"seed":1,"index":16157,"variant_a":2,"variant_b":0,"b_scale":0.3534679882677565,"place_b":[[0.029407260131709426,0.3169452647657647,-0.9479878228089781,-0.9356078167589157],[-0.2098817427104469,-0.9252977282415191,-0.315869859574968,-0.5857831749857942],[-0.9772844351202837,0.20825420344771828,0.03931055351918448,0.04386344227699426],[0.0,0.0,0.0,1.0]],"scene":[[0.9143315759014632,-0.4015391291867224,-0.05257468061258774,-1.3203387968582845],[0.3972236083402655,0.8639945225760665,0.30939759200047817,0.19307582847963678],[-0.07881100358887888,-0.3037758922141843,0.949478295182565,-2.472033113390881],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":5e-9}},"aligned":true,"shift":0.0,"contact":[-2.14352695750617,-0.8434425430598611,-2.1224615965989315],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A crossing's arm running along a ball's seam, a hair from it, cut there
/// twice: one piece is 0.17 microns long, between the touch and the seam, and
/// was ordered on its own where the surfaces lie 1e-14 apart. Every result
/// was declined. Served, the sliver between the arm and the seam was meshed
/// as the rest of the ball.
#[test]
fn an_arm_along_a_ball_s_seam_is_ordered_once() {
    passes(
        r#"{"cell":{"a":"S","b":"B","config":"V"},"seed":1,"index":21198,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.4114321635192515,-0.891921670926594,0.18761478554042735,0.10734433900644991],[-0.15209336668761847,-0.27014404915463786,-0.9507311925649449,0.0026995313969783133],[0.8986607717217291,0.36262642710901427,-0.24680132035841557,0.2817686378257138],[0.0,0.0,0.0,1.0]],"scene":[[0.9819904018157433,0.02938546399143759,0.1866315762344706,-1.2739053903563142],[-0.01961096605233469,0.9983480410787549,-0.05400554494407882,0.49182469021975717],[-0.18791024653341623,0.04937290127408624,0.9809444713476548,-0.9044214724691289],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":1e-7},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.387933664266918,0.41228279870208867,0.17665539254277562],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A ball less a rounded box it touches at its pole: the ball's piece runs a
/// whole turn through the pole, its trims on three branches of the chart, and
/// was summed over 235 degrees of it. The winding about it came out -0.17, no
/// whole number, and the pieces could not be glued into one general body.
#[test]
fn a_ball_s_piece_round_its_pole_is_wound_over_the_whole_turn() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"V"},"seed":1,"index":14127,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.08031412342873005,0.9966727920480133,0.013891982187328383,0.04357220699579799],[0.9820895833855808,0.08150672114137789,-0.16987261290248687,0.7669683091917108],[-0.17043970131225644,9.989420312786306e-10,-0.9853681079761963,0.5117106054011219],[0.0,0.0,0.0,1.0]],"scene":[[0.9102555183205245,-0.4034343296320494,-0.0931430783331335,0.5087895422089206],[0.32079662941426046,0.8293984267384217,-0.45737049782455447,0.4266253450398567],[0.2617716828144003,0.38644403397926846,0.8843848679609727,1.5676183529990766],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":1e-8},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.37838923603577923,-0.2136933603824578,2.8057571641330474],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Two ellipsoids turned about their axis cross four times at its ends. Two
/// scraps under 2e-6 long, followed from beside one of them, came with their
/// four arcs, and the boolean declined for where the scraps stopped.
#[test]
fn ellipsoids_turned_about_their_axis_meet_in_four_arcs() {
    passes(
        r#"{"cell":{"a":"B","b":"B","config":"O"},"seed":1,"index":10094036,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[-0.9607950244136887,0.2772596636041735,0.0,0.0],[-0.2772596636041735,-0.9607950244136887,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scene":[[0.8792749680200763,0.2237209056802541,-0.42050503798991584,-0.49655813277807415],[-0.2744854060559637,0.9594943444295384,-0.06346940105297189,-1.8723035848072787],[0.3892727738688983,0.17122955168234577,0.9050674826525791,2.9900858406331965],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}
