//! Pinned scenes whose result touches itself, or was said to (PK-1408,
//! PK-1409).
//!
//! A tangent crossing pinches a result known from the operands alone
//! (popkern-bool `operation_tangent_pinch.rs`). Each scene of
//! `unsaid_pinches` was served as a manifold body: an arm of the crossing
//! was lost beside the point and a wedge with it.

use popkern_bool::{
    BoolError, BoolOperation, BoolOptions, NonManifoldPolicy, SetExpr, boolean, nary_boolean,
};
use popkern_core::geometry::{Point3, Transform3};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::generated_corpus::scene::{Placed, Scene, place};
use super::generated_corpus::three::third_body;
use super::passes;

fn placed(json: &str) -> (Scene, Placed) {
    let scene: Scene = serde_json::from_str(json).expect("a scene descriptor");
    let placed = place(&scene);
    (scene, placed)
}

/// The contacts a boolean of the scene declines with, or that it served.
fn contacts(result: Result<BRep, BoolError>) -> Option<Vec<Point3>> {
    match result {
        Err(BoolError::NonManifoldResult { contacts }) => {
            Some(contacts.iter().map(|c| c.location).collect())
        }
        Ok(_) => None,
        Err(e) => panic!("declined otherwise: {e}"),
    }
}

/// `op` (`swap`: B first) declines naming the scene's touch; without the
/// mechanism it serves a body that does not hold it.
fn says_its_pinch(json: &str, op: BoolOperation, swap: bool) {
    let (scene, p) = placed(json);
    let c = scene.contact.expect("a touch");
    let touch = Point3::new(c[0], c[1], c[2]);
    let (a, b) = if swap { (&p.b, &p.a) } else { (&p.a, &p.b) };
    let run = || {
        contacts(boolean(
            op,
            a.clone(),
            b.clone(),
            Tolerance::default(),
            None,
        ))
    };
    let patch = (2.0 * Tolerance::default().linear() * scene.scale).sqrt();
    let said = run().expect("served, its pinch unsaid");
    assert!(
        said.iter().any(|q| q.distance_to(&touch) <= patch),
        "{said:?} miss {touch:?}"
    );
    assert!(with_disabled(&[Mechanism::TangentPinches], run).is_none());
}

/// Served with its pinch unsaid: the plane's vertex joined the seam's 1.2e-5 off and one arm passed it by
/// (tier scene 1152, PK-1409).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_torus_crossing_a_planes_side_beside_its_seam() {
    says_its_pinch(
        r#"{"cell":{"a":"P","b":"T","config":"V"},"seed":1,"index":12109,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.5500815086660462,0.5712612187225146,0.6091559355430709,-1.8568038473411574],[0.38286850010631446,-0.8207683107406958,0.4239706259992616,0.14547969655628806],[0.7421738647042401,8.217792472451674e-6,-0.6702073966187185,0.3093913623003165],[0.0,0.0,0.0,1.0]],"scene":[[-0.9520483829505542,0.10609817427699794,0.2869617638925486,0.7866434131265034],[0.2998940927961461,0.13796781952822412,0.9439430141065743,-2.4693628003187604],[0.0605591415660061,0.9847375580273738,-0.16317025520318695,-2.297143541375882],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":9.999999999999999e-6}},"aligned":false,"shift":0.0,"contact":[2.219707596921154,-1.989632933579022,-1.9044722040637216],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Union,
        false,
    );
}

/// Served with its pinch unsaid: one arm of the two was traced, its record 4e-4 off at the touch
/// (tier scene 5643, PK-1409).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_rod_crossing_a_domed_block_half_a_tolerance_deep() {
    says_its_pinch(
        r#"{"cell":{"a":"Y","b":"W","config":"V"},"seed":1,"index":10102112,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.951295928408855,0.3080860908725709,0.010909500611515577,-0.11700920440946894],[-0.20219385909035725,0.6502577407068809,-0.7323131256484018,0.11344833787136754],[-0.23270947539557438,0.6944406607202958,0.6808806567963844,-0.401071231887149],[0.0,0.0,0.0,1.0]],"scene":[[0.9350986858786419,-0.06550389528618861,0.34828104652761843,2.8251121639185346],[0.00731935773869356,0.9861293423883194,0.16581720985191448,-0.5006258893218578],[-0.35431183252938375,-0.15250626145544602,0.9226076986165642,2.306714451395594],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-0.5,"rung":{"offset":-0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[2.4819708833319365,-1.4516586903564281,1.5376855181665852],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Subtraction,
        false,
    );
}

/// Served with its pinch unsaid: the arms were joined 2.4e-4 past the touch
/// (tier scene 13049, PK-1409).
#[test]
fn a_ball_crossing_a_revolved_body_at_its_pole() {
    says_its_pinch(
        r#"{"cell":{"a":"S","b":"R","config":"V"},"seed":1,"index":10094,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.0061387132623388465,-0.6706443578735601,-0.7417536393249736,-0.31032014770814526],[-0.2706138078527897,0.715203842387918,-0.6444002101434883,-0.26959151162001604],[0.9626684180957098,0.19677298871013416,-0.18587605471169555,-0.4723416552661075],[0.0,0.0,0.0,1.0]],"scene":[[-0.3392636953245082,-0.1790972545817769,-0.9234848772102495,2.153176932783662],[-0.9405591140021394,0.048125190698171005,0.3362030920259,-0.6077712846089618],[-0.01577016494112299,0.9826536212834791,-0.18477868512410955,-0.564051436969879],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.4460557608780116,-1.0784556134452217,-0.30536127779612565],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Subtraction,
        false,
    );
}

/// Served with its pinch unsaid: the radial order round an arm's edge was undecided and the fallback kept one wedge
/// (tier scene 15278, PK-1409).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn two_rings_crossing_beside_a_seam() {
    says_its_pinch(
        r#"{"cell":{"a":"T","b":"T","config":"V"},"seed":1,"index":15137,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.29908744039732926,-0.4101274160463803,0.8615928305201324,1.8180589897668318],[-0.8913674250546623,-0.20221144853170142,-0.40567800486855626,1.173857914697649],[0.34060360618759655,-0.8893289788879203,-0.3050953142252013,-0.6500210963017494],[0.0,0.0,0.0,1.0]],"scene":[[-0.5169030634501499,0.8069678942243453,0.28568171220254235,-0.31164111924376625],[-0.8506775603589699,-0.4469061034966801,-0.2768079170817304,2.2604738555096127],[-0.09570220111137297,-0.38610588230243353,0.9174766135187851,0.16957912522785845],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":9.999999999999999e-6},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.7843534902008974,1.2619638339153916,0.3373738143469411],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Subtraction,
        false,
    );
}

/// Served with its pinch unsaid: the common kept one wedge of two
/// (tier scene 15636, PK-1409).
#[test]
fn a_ring_crossing_a_revolved_body_beside_its_seam() {
    says_its_pinch(
        r#"{"cell":{"a":"T","b":"R","config":"V"},"seed":1,"index":15135,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.9110877391420595,-0.41221243033220795,0.00020943883382548018,0.18747290368467728],[0.3751197119729202,0.828893136030434,-0.41499562736369405,0.25990460499209606],[0.17089275372105148,0.3781759925236492,0.909823381434215,-1.044421552080233],[0.0,0.0,0.0,1.0]],"scene":[[0.5279743354780716,0.020168639975094077,-0.8490208048322749,1.9023246661912045],[0.5018845015746619,0.7990586106440891,0.33108500998186485,1.7958489823493178],[0.6850949190846785,-0.6009147715916904,0.4117601111415051,-1.4156373540097287],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":9.999999999999999e-6},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[2.550412139137361,2.204458824580851,-0.8505251753828577],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Intersection,
        false,
    );
}

/// Served with its pinch unsaid: a wedge's record was half registered and the wedge went with it
/// (tier scene 17937, PK-1409).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_revolved_body_crossing_a_nurbs_ball_at_milli_scale() {
    says_its_pinch(
        r#"{"cell":{"a":"R","b":"Q","config":"V"},"seed":1,"index":7065,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[-0.4515266693234377,0.46744547829712896,-0.7600120997124002,0.3806893404019237],[-0.20600776046326721,-0.8833870876237998,-0.42093711650132515,0.35687120429973657],[-0.868150027079762,-0.03349594362171802,0.4951702255207785,-1.0340025470193204],[0.0,0.0,0.0,1.0]],"scene":[[0.0006852161659348792,-0.0006851183062815002,0.0002471673771748053,0.0024861544931582386],[0.0006310849025811516,0.0007279035620979331,0.00026811984264369385,0.0008998101516309754],[-0.00036360782675245394,-0.00002773645044177424,0.0009311391075673111,-0.0007112665776939417],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.0013046497345190254,0.0008119793180864057,-0.0015455543088750655],"curve":[],"curve_closed":false,"third":null}"#,
        BoolOperation::Subtraction,
        true,
    );
}

/// A cutter's rim dips 5e-7 through the union's cap: the lens it bounds is
/// thinner than the tolerance and was dropped, and the cavity's rim lay
/// on the cap unsaid, the body failing `validate_all` (tier scene 3708,
/// PK-1408). The partition and the fold both name the touch.
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_cutters_rim_resting_on_the_cap_is_said() {
    let (scene, p) = placed(
        r#"{"cell":{"a":"Y","b":"F","config":"X3"},"seed":1,"index":10114216,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.7177330741337313,-0.6664598880354035,-0.20171874462821066,-1.0695385686266332],[0.6448227745156289,-0.745486509557049,0.16868151509402113,0.5397713765951742],[-0.26279806650831805,-0.009004538205005144,0.9648088383359705,-0.6041955878349543],[0.0,0.0,0.0,1.0]],"scene":[[-0.0007022663900256654,-0.0007087449041365682,0.00006710125409235495,0.0002105591342877764],[0.0004034815328771072,-0.00047389673502245703,-0.000782703351955385,0.00002362846293580745],[0.0005865360773792691,-0.0005225921405795364,0.0006187672296890312,0.00008155987422388523],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[-0.7184684235254237,-0.6915375464347725,-0.07469234410478501,-0.4854813178744279],[0.5866279298694305,-0.5447472287992778,-0.5992646565688771,-0.1035380325912782],[0.37372556280511393,-0.4743693482788307,0.7970589219872762,-0.3696105672220566],[0.0,0.0,0.0,1.0]]}}"#,
    );
    let third = scene.third.as_ref().expect("a third body");
    let sim = Transform3 {
        matrix: scene.scene,
    };
    let (c, _) = third_body(scene.cell.a, third, &sim);
    let tol = Tolerance::default();
    let rim = Point3::new(0.00042846, 0.00098886, -0.00084268);
    let decline = BoolOptions {
        non_manifold: NonManifoldPolicy::Decline,
    };
    let expr = SetExpr::body(0)
        .or(SetExpr::body(1))
        .minus(SetExpr::body(2));
    let union = boolean(BoolOperation::Union, p.a.clone(), p.b.clone(), tol, None).expect("A + B");
    for result in [
        nary_boolean(&[&p.a, &p.b, &c], &expr, tol, &decline),
        boolean(BoolOperation::Subtraction, union, c.clone(), tol, None),
    ] {
        let said = contacts(result).expect("served, its touch unsaid");
        assert!(said.iter().any(|q| q.distance_to(&rim) < 1e-6), "{said:?}");
    }
}

/// Was a sound body refused: the two images of a fitted intersection curve named points 1e-4 apart, one inside a face the curve never enters
/// (tier scene 4730, PK-1408).
#[test]
fn a_lens_beside_another_bodys_wall_is_valid() {
    passes(
        r#"{"cell":{"a":"Y","b":"R","config":"X3"},"seed":1,"index":10107153,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.9544369490041128,0.26287680052484474,0.1412299476794576,0.08268881641689152],[0.2183562503618993,-0.9378011458335416,0.2699065742089064,-0.0400997732707713],[0.20339778342846535,-0.2267703653900071,-0.9524728568716642,-1.2206903994785943],[0.0,0.0,0.0,1.0]],"scene":[[0.00032770650812099513,0.0009392186658222703,0.00010235595882106175,-0.0002602236176275463],[0.000929034253929857,-0.0003400449621506382,0.00014582447922404867,-0.0013933693795190117],[0.00017176670096423857,0.000047304560953524686,-0.00098400125962971,0.002136702674323235],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[0.999873995797172,0.01473666391619994,0.005901124063934467,0.6015283434279562],[-0.014721454491837177,0.9998882203667888,-0.002612575239248563,0.6698441675250233],[-0.005938965081707649,0.0025253729144303363,0.9999791753758682,-1.2450393604381103],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Was a sound body refused: a march beside the seam vertex two faces share ran on across one of them, its image on the other standing still
/// (tier scene 15634, PK-1408).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn faces_sharing_only_a_seam_vertex_are_no_self_intersection() {
    passes(
        r#"{"cell":{"a":"T","b":"R","config":"V"},"seed":1,"index":13120,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.5438937654979977,0.2725733768961851,-0.7936518922423228,1.0518573410684193],[-0.5861329707585905,0.5534260700219298,0.5917497153440733,0.32988706456862277],[0.600522865877827,0.7870345222590255,-0.14124074599912412,0.37308124901128736],[0.0,0.0,0.0,1.0]],"scene":[[0.6510371252208005,0.6675376144648092,0.36130900190677184,0.40932445764433334],[0.49519794181469046,-0.012775438107297588,-0.8686862417488037,2.946979537382954],[-0.5752648607439275,0.7444664676503558,-0.33888053726567313,0.16217009843142227],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":1e-6},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[1.3288800829552936,4.314486898702448,-0.6388954817473359],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Was expected to pinch, though a rim ends one wedge 0.88 tolerances thick
/// (tier scene 3030, PK-1409).
#[test]
fn rods_whose_wedge_a_rim_ends_inside_the_tolerance_serve() {
    passes(
        r#"{"cell":{"a":"Y","b":"Y","config":"V"},"seed":1,"index":10098072,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.7366026028259968,-0.6404294597810849,-0.21740909032162076,-0.3020776901929477],[0.6761822611377029,-0.703981758838194,-0.21722622527168808,-0.018393013513234857],[-0.013933959690994924,-0.30701757322275636,0.9516018361162084,1.9093310163684194],[0.0,0.0,0.0,1.0]],"scene":[[-0.0006714223883790566,-0.0007205422667380945,-0.00017323630747418978,-0.00013538120177755442],[0.00022382393282986915,0.000025678191560846386,-0.0009742912693700663,0.0026393036792666563],[0.0007064664347836587,-0.0006929354027051105,0.00014403369120443089,0.0012596088773656415],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0003094035858632285,0.0016029579998604031,0.0024230408772269603],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Was expected to pinch, though the cone's rim ends one wedge 0.13 tolerances thick
/// (tier scene 7698, PK-1409).
#[test]
#[ignore = "known gap: PK-1428 a near-tolerance generated scene at 1 m and the 1e-8 resolution"]
fn a_cone_whose_wedge_its_rim_ends_inside_the_tolerance_serves() {
    passes(
        r#"{"cell":{"a":"C","b":"R","config":"V"},"seed":1,"index":18179,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.7866688633706513,0.5826510197232708,0.2041320372174837,0.3243435438894937],[-0.5303679727345794,0.4685487459039104,0.706520973651374,-0.8106205293832748],[0.31600935571678884,-0.6640631460390688,0.6776121495163397,-1.9355036167234871],[0.0,0.0,0.0,1.0]],"scene":[[-0.5331046720607968,0.3254133920432587,-0.7809644888891241,-1.2692546060058578],[-0.2602962319777238,0.8152147232206556,0.5173691396502782,0.7723455088206572],[0.8050125963270074,0.47909401929388606,-0.34989089789773076,-2.3067033463710627],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.001}},"aligned":true,"shift":0.0,"contact":[-1.0930745429981708,-0.43477952841543965,-1.3419521450623213],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Was expected to pinch, though one wedge closes 0.04 tolerances thick
/// (tier scene 15971, PK-1409).
#[test]
fn a_ring_whose_far_wedge_closes_inside_the_tolerance_serves() {
    passes(
        r#"{"cell":{"a":"T","b":"Q","config":"V"},"seed":1,"index":7063,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[-0.5148842322805237,-0.06176376133673883,-0.8550318503625662,-1.15079815858766],[-0.8291226812095779,-0.21756097195729057,0.5149978669711555,-0.17630194431745178],[-0.21782976576385668,0.974090581653748,0.06080897861932866,1.1963591387105756],[0.0,0.0,0.0,1.0]],"scene":[[0.0007365547135673695,-0.0006588069771037178,-0.00015316827622308688,-0.0018901926798093347],[8.595947536633953e-6,0.00023555293448999007,-0.0009718235049324037,-0.000765163222377315],[0.0006763233424979785,0.0007144845568468334,0.00017916069440517994,0.0025168218915856723],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.0029641999242068055,-0.0011314081439923267,0.001743436243467459],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
