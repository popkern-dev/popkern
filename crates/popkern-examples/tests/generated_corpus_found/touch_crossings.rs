//! Pinned scenes of the tangent crossings (W3 V cells, tangency design
//! §4.8): two faces crossing at their touch.

use super::passes;

/// Failed at 4785b1bc (W3 V cells, tangency design §4.8): cylinders a thousandth across crossing at their touch; the medial sampler stepped in the raw cylinder chart (u in radians, v in length, a thousand times stretched at that scale), the common's B-wall sector at the touch sampled 1.5e-8 off A, classified outside and its loop broke (`fragment_sample_interior::chart_speeds`).
#[test]
fn cylinders_a_thousandth_across_crossing_at_their_touch_keep_all_four_sectors() {
    passes(
        r#"{"cell":{"a":"Y","b":"Y","config":"V"},"seed":1,"index":7064,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.946760748178558,-0.3187237517247331,0.045379023732201734,-0.18479623501810183],[-0.31154046477424435,-0.942570017030637,-0.12043380672847746,-0.07677959516226207],[0.08115802188708682,0.0998845988197136,-0.9916836402815163,0.4251352833734296],[0.0,0.0,0.0,1.0]],"scene":[[-0.0004414517913640861,0.00009014376021195957,-0.0008927454387429197,-0.00001917114572989931],[-0.0002540191826330988,0.0009416836689088568,0.00022069463646578986,0.0014455735417985593],[0.0008605780445467173,0.0003242005092611723,-0.0003928096982496038,0.0006922486989175569],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0007497806308313036,0.0016262388759384098,0.001240698523791016],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 0e00e593 (W3 V cells, tangency design §4.8): a cylinder and a frustum crossing at their touch; the march accepted the crossing four steps ahead and pushed it straight after its last sample, so the branch records ran a chord 0.16 off both surfaces into the crossing and their ends dangled in the walk (`marching_crossing::Crossing::approach`). Failed again once trim residues kept to openings (PK-1456): the lens on the frustum wall, both ends on its top rim 0.043 apart, was self-welded shut at its midpoint when the face pair's median record extent lifted the slop gate over the gap (`intersect_consolidate_gap::closure_gap_on_a_boundary`).
#[test]
fn a_cylinder_and_a_frustum_crossing_at_their_touch_reach_the_crossing_on_both_surfaces() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"V"},"seed":1,"index":10090000,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.9200135923948783,0.2759468277015659,0.2782594797848108,0.011839699829592543],[0.2461883782422694,-0.9594230224474964,0.13747271153269716,-0.050007202012238905],[0.3049037097627914,-0.057972513134701406,-0.9506171235012203,0.6237019696881888],[0.0,0.0,0.0,1.0]],"scene":[[-0.6383288481008718,-0.19103664595479689,0.7456817562369056,-2.932244993817484],[-0.39380306794476927,0.9133938496726063,-0.10310586335191621,-2.0862547620306184],[-0.6614041316468333,-0.35946721030241147,-0.6582764611908132,2.040161450901463],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-3.682196813787713,-2.236433091653639,1.3860767707309969],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 0e00e593 (W3 V cells, tangency design §4.8): a cylinder and a cone crossing at their touch; a fragment beside the touch sampled within the tolerance of the other operand read its side by noise, and the loops broke where kept and dropped fragments met; its negative control (the deep sample off) still fails (`cellular/fragment_sample_deep.rs`).
#[test]
fn a_cylinder_and_a_cone_crossing_at_their_touch_sample_their_fragments_clear_of_each_other() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"V"},"seed":1,"index":2020,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.2345802851432116,-0.9518806455138263,-0.19721898113090164,-0.44949666997381466],[0.8689928773644473,-0.11440943020723415,-0.4814165154723244,-0.4899865502292794],[0.4356873522515754,-0.28431271335597624,0.8540156978136727,1.969735405850133],[0.0,0.0,0.0,1.0]],"scene":[[0.3957520397722035,-0.9178141616396256,-0.031583028827074255,2.2861756534838626],[-0.3197704406372713,-0.1699572913769341,0.9321273434474826,2.9198031555505652],[-0.8608874423005517,-0.3587919784520934,-0.36075078362721114,2.4062792339887267],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-0.5,"rung":{"offset":-0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.242388143820475,3.329840176755608,2.522871516234948],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 97ab1a60 (W3 V cells, tangency design §4.8): a sphere
/// crossing a filleted box's round at their touch. Two records re-anchored
/// onto the crossing's vertex from their own ends 1.1e-3 rad along the
/// fillet's chart departed it the wrong way round inside its zone; the
/// wedge matching paired them with the wrong neighbours and three regions
/// of the round walked as one loop (`chart_embedding_zone`: a run's
/// direction is read where it leaves twice its node's zone).
#[test]
fn a_sphere_crossing_a_round_at_its_touch_reads_departures_past_the_zone() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"V"},"seed":1,"index":1009,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.1925428437821122,0.20040734052957243,0.9606061373789785,0.3365448632480087],[0.07897669400561796,0.9725827743755888,-0.21873597964629707,-0.5623630206818578],[-0.97810527813331,0.11798154453026247,0.17143634398228855,-0.3878391730618679],[0.0,0.0,0.0,1.0]],"scene":[[0.824785271569115,-0.0830563959228049,-0.5593128738898966,-0.27999142648171205],[0.5480394931305265,-0.12612023939189929,0.8268895931047662,1.2402065708123775],[-0.13921914297932136,-0.9885319015145866,-0.05850393077442717,2.3281736578741423],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.6993793531835348,0.24447554097452273,2.2314648570547186],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ffcb5603 (W3 V cells, tangency design §4.8): a domed block
/// crossing a sphere at their touch 1e-5 off the sphere's seam. The
/// crossing joined the seam's vertex, and its branch running along the
/// seam took an endpoint-refined direction a hair across it; sorted
/// through the outside half-plane, its arrival paired with its own twin
/// and the sphere's loops broke (`chart_walk_seam_side`: a ray at a seam
/// copy is read along the seam, inside); the declined differences name
/// the seam vertex, inside the touch's tolerance patch
/// (`judge_contact::on_touch`).
#[test]
fn a_domed_block_crossing_a_sphere_at_its_touch_beside_the_seam_closes() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":15136,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.7660180803144425,0.6421403793274221,-0.02953021958284019,-0.00966712174222828],[0.6351580554567615,0.7631609691814385,0.11899403223033014,-0.02399352692643358],[0.09894718399106472,0.07239522329050453,-0.9924557352471477,-0.5402930007236637],[0.0,0.0,0.0,1.0]],"scene":[[0.9707613213571477,0.11433784292783923,0.2110670856186098,-2.622382300761564],[-0.11734490578307201,0.9930897056790087,0.0017348086758825591,0.9263075631544786],[-0.20941019565361843,-0.026451732438324934,0.9774700383169422,1.0767479235418982],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":9.999999999999999e-6},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-2.6093009661276017,0.8875172283809569,-0.3226534444052507],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ffcb5603 (W3 V cells, tangency design §4.8): the same pair
/// half a tolerance apart with the touch on the sphere's seam; the
/// branch along the seam turned back on itself as in the scene above
/// (`chart_walk_seam_side`).
#[test]
fn a_domed_block_crossing_a_sphere_on_its_seam_closes() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":19175,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.03625402174081305,-0.8031159891985973,0.594718718219946,0.44385294582728996],[-0.9972316808840123,-0.00958622204179621,-0.07373655123623157,-0.017837043952706126],[0.06492010897144798,-0.5957455935552726,-0.8005451687510279,-0.332512035544828],[0.0,0.0,0.0,1.0]],"scene":[[-0.04612104176668141,0.8843608290478449,-0.46451993881012754,1.4018083552165033],[-0.9846623354900848,0.038081153840133206,0.1702642381400629,-2.7403356973101625],[0.16826447805038336,0.46524805186912144,0.8690404568594142,2.413656601690593],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.5,"rung":{"offset":0.5,"scale":1.0,"steer_a":{"Seam":0.0},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[1.784765471380901,-3.9301898913705404,1.7831085511377607],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ffcb5603 (W3 V cells, tangency design §4.8): two cones
/// crossing at a tangent touch, half a tolerance into each other, with
/// B's rim 4.4e-4 from the crossing. Two of the crossing's arms leave B's
/// face across the rim within the touch's tolerance patch; the clip kept
/// each arm's piece from the crossing to the rim, and the endpoint
/// refinement's far re-trim then moved the piece's other end, the arm's
/// own end at the crossing, onto the rim's junction: one arm became a
/// stub along the rim, dead-ending on A's cone while it split B's, and
/// every boolean declined (`clip_boundary_edges::is_open_source_end`:
/// a record's own end is no crossing to re-trim).
#[test]
fn a_cone_crossing_a_cone_beside_its_rim_closes() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"V"},"seed":1,"index":10095045,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.48909022849169576,0.8697944183651308,-0.06517989087751325,-0.26700692395650927],[-0.7930041636351831,0.47453979834844834,0.3820423749280669,0.619322909531233],[0.3632287775647801,-0.1351652675959234,0.921843373672837,-0.24864169190636987],[0.0,0.0,0.0,1.0]],"scene":[[0.6473771445111265,0.522207018653795,-0.5551600331736202,-0.9161053123890781],[-0.26730379638866175,0.8376897416714346,0.4762610388585802,2.3604793648239886],[0.7137587219788133,-0.15992412690760624,0.6818891115364807,-2.428106078625263],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-0.5,"rung":{"offset":-0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-1.0974600930854885,2.0440189707067415,-4.142888228331109],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ffcb5603 (W3 V cells, tangency design §4.8): a cylinder
/// crossing a ball at their touch 1e-5 from the ball's pole. The arms of
/// the crossing end at it, and the endpoint refinement's near tier
/// dragged their own ends there 1e-5 onto the junction at the pole, as
/// it corrects a clip crossing's fit slop
/// (`clip_boundary_edges::is_exact_touch_end`: an end at an exact touch
/// of the two surfaces is no crossing to refine).
#[test]
fn a_cylinder_crossing_a_ball_beside_its_pole_closes() {
    passes(
        r#"{"cell":{"a":"Y","b":"S","config":"V"},"seed":1,"index":20183,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[0.8257437675475344,-0.13022101943485498,0.548807540449064,-0.3292811310233435],[-0.5421083200707377,0.08548851249779363,0.8359487326032603,-0.501571467242693],[-0.1557748364354346,-0.9877925897313979,-2.2916917654570133e-6,0.9612752185995364],[0.0,0.0,0.0,1.0]],"scene":[[0.41006791400245285,0.05853394084970309,0.9101747544698657,-2.1470702197160643],[0.5316841989687351,0.7954898825983172,-0.29070218308552476,-1.2323324991984252],[-0.7410507529667933,0.603133173065716,0.29508330531399035,-1.035982201217023],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":9.999999999999999e-6}},"aligned":true,"shift":0.0,"contact":[-1.0529596754964736,-0.7463525011576977,-0.6743254517633015],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ffcb5603 (W3 V cells, tangency design §4.8): two cones
/// crossing at a tangent touch with B's rim 3e-4 from it, touching A's
/// cone. The arms' own ends at the crossing were dragged onto the rim's
/// junction (`clip_boundary_edges::is_exact_touch_end`); kept, two arms
/// of the crossing run to the rim's touch and bound a lens
/// 1e-7 deep on both cones, whose samples read their side by noise: A's
/// read Outside beside an Outside neighbour across an arm, and the union
/// kept both sides of the lens (`lens_fragments`: a lens takes the side
/// its neighbours across its records agree on).
#[test]
fn a_cone_crossing_a_cone_at_its_rims_touch_closes() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"V"},"seed":1,"index":10090011,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.10503805547028794,0.9794379949888413,-0.1722446541267949,-0.4798520087985809],[-0.49165643982119356,0.09940964411194615,0.8650963344274935,1.4483270373780548],[0.8644309990307901,0.1755532301889507,0.4711052019293095,-1.0662028081044626],[0.0,0.0,0.0,1.0]],"scene":[[0.1449435143685564,-0.9198997457095992,0.364384186657307,1.0612863103163503],[0.7433686438073941,0.3442877669155191,0.57347100445993,1.6648574699672594],[-0.65298884909809,0.18775087588541425,0.7337269052977491,-2.7515287808416606],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.27460465418162716,0.012881397808823802,-2.832513339045187],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at dfe69276 (W3 V cells, tangency design §4.8): a cylinder a
/// millimetre across crossing a rounded box's strip at a tangent
/// crossing, the normals aligned. On the cylinder's chart (u an angle,
/// v a length) the four records leaving the crossing hook inside its
/// touch band, and each endpoint-refined direction read 50 degrees off
/// its chord in space, mirrored across u, while the chart's cosine
/// passed it: the wedge matching joined the wrong wedges, Common
/// declined a pinch and B - A served. A refined direction is held to
/// its chord in space (`chart_embedding_zone::drop_refined_off_course`).
#[test]
fn a_cylinder_crossing_a_strip_at_a_tangent_crossing_pairs_its_wedges() {
    passes(
        r#"{"cell":{"a":"Y","b":"L","config":"V"},"seed":1,"index":10119266,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[-0.44018462140588,0.6809516375323381,-0.5852711904918857,-0.44395906775431426],[-0.37865456501446326,-0.7318000083372539,-0.5666475696509274,0.24196942947548572],[-0.8141610525390354,-0.027813937866153382,0.5799725557204478,0.6278095684307079],[0.0,0.0,0.0,1.0]],"scene":[[-0.00046125944991050566,-0.0008764654370738455,0.00013801470024316575,0.0010933709766411948],[0.0006857969742043871,-0.00025348830471475203,0.0006822215106143667,0.0024576645586255994],[-0.0005629584620914451,0.00040933118252558555,0.0007180012207314421,0.0020215396754199306],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.00030297157159889254,0.003500545322639615,0.002639170374922046],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 4cfacba0 (W3 V cells, PK-1292): a cylinder and a cone
/// crossing at their touch, the cone's seam 1.0e-3 from it. The seam
/// lies within the tolerance of the cylinder along a stretch, and the
/// edge-face solver placed its pierce at its own closest approach, 8e-7
/// off the cylinder, where no record passes; the crossing's arms crossed
/// the seam unsplit and the cone's walk overwrapped its period. The
/// pierce is where the arms cross the seam
/// (`intersect_edge_face_zone`), and the triangle the arms and the seam
/// bound, within the tolerance of the cylinder everywhere, takes its
/// side from its neighbours across the arms (`lens_fragments`).
#[test]
fn a_cylinder_and_a_cone_crossing_beside_its_seam_split_the_seam_at_the_arms() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"V"},"seed":1,"index":18166,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.6303461664810618,-0.3219033067576193,0.7064290279293027,0.7138972905647312],[-0.7140874549815948,-0.5973972915296574,0.364959700118984,-0.16875628013188998],[0.304537053641324,-0.734503054569237,-0.6064342056545967,1.105881917475334],[0.0,0.0,0.0,1.0]],"scene":[[0.247549057808925,-0.9207730254255693,0.30149046357481657,-2.3797441858251656],[-0.5577192581063304,-0.3898737043657451,-0.7327671688752548,2.0118597763344033],[0.7922554468826568,0.01324878457730222,-0.6100457168048852,0.6814764818911634],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.001}},"aligned":true,"shift":0.0,"contact":[-1.2053925641631258,0.7063769212337223,0.7272240763057022],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 4cfacba0 (W3 V cells, PK-1292): two cylinders crossing at
/// their touch, one's seam 8.3e-4 rad from it; the seam's pierce of the
/// other cylinder is where the crossing's arms cross the seam
/// (`intersect_edge_face_zone`).
#[test]
fn two_cylinders_crossing_beside_a_seam_split_the_seam_at_the_arms() {
    passes(
        r#"{"cell":{"a":"Y","b":"Y","config":"V"},"seed":1,"index":17158,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.7293880422698524,-0.6840998655202145,-0.0006766010471870083,0.3996829663852828],[-0.3989543107215397,-0.426168553732875,0.811921068679666,0.3806069162719515],[-0.555723439986522,-0.5919355858574938,-0.583766837397511,-0.29956077401375314],[0.0,0.0,0.0,1.0]],"scene":[[0.9057336996434773,-0.2234976819294158,0.36013226945431753,0.20285220252393055],[0.1836935130154468,-0.5587404008249708,-0.8087433818968752,-1.055136624036749],[0.38197271971461966,0.7986600970739235,-0.4650149360350567,1.728389557959356],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Seam":0.001},"steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[1.280092700550568,-0.8141177126257689,2.1997136651997224],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 7236bb0e (W3 V cells, PK-1131 per shell): a cylinder
/// crossing a cone at their touch, a millimetre across. Two arms of the
/// crossing close again 3.8e-5 on, and B − A kept the lens between them
/// on both faces, a shell of its own (signed volume −4.7e-17) touching
/// the body at the touch and the second crossing: the general policy
/// served it and failed validity, the split policy declined on the
/// invalid piece. The lens's faces lie at most 3.4e-7 apart: it has no
/// inside, is dropped (`postprocess::thin_pieces`, its probes read on
/// the cylinder's lens by the even-odd trim, which is 1.6e-5 wide,
/// inside the classifier's boundary band), and nothing pinches.
#[test]
fn a_lens_wedge_under_the_tolerance_leaves_no_pinch_at_the_touch() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"V"},"seed":1,"index":10111190,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[-0.9055163763978684,0.020171811643804494,0.42383155862946426,0.17640733428336974],[-0.2208686540004439,0.8304671060873738,-0.5114112077251486,-0.8988675667302306],[-0.36229425851827446,-0.5567023295459341,-0.7475462437353453,-1.525987290798864],[0.0,0.0,0.0,1.0]],"scene":[[0.00023192764302517216,0.0007332964500143652,-0.0006391290048160216,-0.0023302275463820514],[-0.0009615269037147537,0.00027227068454555335,-0.00003653337884476149,-0.0008407478272279016],[0.00014722629464028288,0.0006230128335222525,0.0007682313632188333,0.00013061380054471926],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.002062475542152417,-0.0016130137948088858,0.00009309668858683911],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// PT-V 10111191: a box's side crosses itself on a torus 4e-6 from the box's
/// edge. The union and the common were served without their pinch: the wedge
/// at the edge was read along its bisector alone
/// (`operation_tangent_pinch.rs`), and the general policy lost the crossing
/// where three fits rounded off the corner its two passes make: the
/// section's, and the clip's as it moved
/// their ends on to the edge (`clip_reauthor::reauthor_moved_end`).
#[test]
fn a_crossing_beside_a_boxs_edge_is_kept() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"V"},"seed":1,"index":10111191,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[-0.9900245335780324,0.14015329601531012,-0.014438716343370211,0.4694535559024012],[0.08393444097972493,0.504365637919706,-0.8594011362008251,0.5864326564526695],[-0.11316550945858249,-0.8520401146083987,-0.5110980439867547,0.43465414673680136],[0.0,0.0,0.0,1.0]],"scene":[[-0.00041706152759357856,-0.00042826852360803593,0.0008016518907156048,0.002290528112648156],[0.00090664464007822,-0.00013424005657774668,0.000399968878573619,-0.0017346319320928048],[-0.00006368028595056519,0.0008936250214136781,0.00044427372450400195,-0.0012459504752063086],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0012863105070074524,-0.0016812679844732923,-0.0008239739425861997],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed until PK-1428 (generated corpus YT-V 18165): a rod crossing a ring
/// at their touch, 1e-3 from the edge between two of the ring's patches. One
/// of the four arms was drawn 1.2e-3 along itself to that edge, as a curve's
/// end is where a clip cut it a little off the edge; it cut the ring's patch
/// and not the rod (`ff_junction_refine`: an end at a tangent place is the
/// curve's own).
#[test]
fn a_rod_crossing_a_ring_beside_its_patches_edge_closes() {
    passes(
        r#"{"cell":{"a":"Y","b":"T","config":"V"},"seed":1,"index":18165,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.871606143966304,0.0029401182370297515,-0.49019800642693667,-1.4459105272337553],[0.41997508714230114,0.511276549589601,0.7498114536465609,-0.5001533415803322],[0.2528312796708653,-0.8594112202807831,0.44439700547538374,-1.2958991061549778],[0.0,0.0,0.0,1.0]],"scene":[[-0.03811588489859023,-0.3815302513761489,-0.923570163335331,0.07839542103376251],[0.25805476006007805,0.8891334560666182,-0.3779542804538222,0.7521569614889234],[0.9653781228765923,-0.2527377387488533,0.0645655890036124,-0.4840617855477758],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.001}},"aligned":true,"shift":0.0,"contact":[1.0220520955590557,0.9258895721146684,-1.3219099010934903],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Declined "1 intersection curve(s) cut only one of the two faces": a cone's
/// wall touches a dome 2e-6 inside the cone's rim. One of the four arms at the
/// touch hugs the rim and was cut to end on the rim's place, the other three
/// on the touch. All four end on the rim's place now.
#[test]
fn the_arms_of_a_touch_beside_a_rim_end_on_one_place() {
    passes(
        r#"{"cell":{"a":"C","b":"W","config":"V"},"seed":1,"index":7070,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.7533431151111859,0.02793790080089298,0.6570339600153207,0.9017897319333574],[-0.4081916513918538,-0.8032028098946857,-0.4338718957379849,0.8671039128453587],[0.5156100528971149,-0.5950501826536319,0.6164913247364587,-1.364846154988734],[0.0,0.0,0.0,1.0]],"scene":[[-0.0009249745080784755,0.00034459063603009435,-0.00016024809816455663,-0.0019426728356592524],[0.00037116358375631123,0.0007286025676688289,-0.0005756525796689888,0.0002300797616145145],[-0.00008160731277375891,-0.0005919422201083183,-0.0008018382970119857,-0.00027677576710854535],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.002601833517123919,0.00037153709640019947,0.0011240927087731779],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Declined the same way: where two cones touch, each one's rim meets the
/// other cone, 3.7e-6 apart. The base's curve between the two places runs
/// along the rim, and the two were made one in the middle of it, a place no
/// other pair of faces had.
#[test]
fn the_places_of_two_rims_beside_a_touch_stay_apart() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"V"},"seed":1,"index":10100091,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.07127751011396674,-0.0119853897554279,-0.9973845131063367,-1.7555775116766275],[0.7716769024439424,-0.6329113806623357,0.06275302751755624,-0.061184297454595304],[-0.632008128734494,-0.7741314711730217,-0.035863498895352064,-1.9051381121806579],[0.0,0.0,0.0,1.0]],"scene":[[0.0009612291691160831,-0.0002588601439447725,0.00009502584026093285,0.002703341507830416],[0.00024810687639230736,0.0009622789826557161,0.00011163394387878807,-0.002044730508290137],[-0.0001203389476738808,-0.00008372923871606449,0.0009891956086926243,-0.001460002013678563],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.002143418613346156,-0.0033993117397276558,-0.002564531397918333],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Two cones two resolutions past touching: their curve bends hard beside the
/// place, and its outline on a face was drawn 3 mm off it, sampled too evenly
/// to see the bend. The common declined, and the other operations served the
/// edge with a tolerance of millimetres.
#[test]
fn a_cone_curve_bending_beside_a_near_touch_keeps_its_outline() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"V"},"seed":1,"index":10090003,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.5343272591188564,0.2257580281369196,-0.8145720918950391,0.09954203067100577],[-0.42291098443603914,-0.9057873225079761,0.026374715679448824,-0.7130980367471387],[-0.7318747703028642,0.3585842148164938,0.5794624073040183,-1.7045127978731376],[0.0,0.0,0.0,1.0]],"scene":[[-0.44380617395213917,0.11012099749869192,-0.8893308978506576,-0.731354316657661],[0.8667583791372868,0.304721506128946,-0.39480972112881146,1.704457692940224],[0.22752141032717504,-0.9460539993110328,-0.23068558305696824,2.0638095077122625],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":2.0,"rung":{"offset":2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.3286838052306926,1.7254323503092377,3.5611055225300916],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// The same two resolutions short of touching.
#[test]
fn a_cone_curve_bending_beside_a_near_miss_keeps_its_outline() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"V"},"seed":1,"index":4041,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.7127977416466984,0.5599256927825924,-0.42237731717659804,-0.7955107997625788],[-0.6801540362883765,0.6988347647629565,-0.2214056423836872,0.03321427555568923],[0.17120124539265547,0.44509907899324785,0.8789635620748828,-0.5659639299952962],[0.0,0.0,0.0,1.0]],"scene":[[0.32767417029588314,-0.8085048685986487,0.48882462660261555,-0.2318019622106018],[-0.01774044808768871,0.5120328215199743,0.8587826652814682,-0.20321264226428948],[-0.9446242187359759,-0.2900728652228196,0.1534366913057997,-1.0609728352110368],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-1.9677671201186837,-0.7573120344591325,-0.8659592446400172],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A plane touches a dome 6e-6 from its rim, which dips under the plane by a
/// fifth of the resolution. Two of the four arms of the touch run out over the
/// rim. One was never followed: its start, found from the rim, slid onto the
/// other. Both end at the one place the rim meets the plane, with nothing
/// deeper than the resolution between them, and part nothing.
#[test]
fn arms_out_over_a_rim_that_rests_on_the_plane_part_nothing() {
    passes(
        r#"{"cell":{"a":"P","b":"W","config":"V"},"seed":1,"index":7064,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.2968227808850086,0.35876620661736824,0.8849762967091684,-2.4225560705179863],[0.883530985526079,0.4547927690477567,0.11196666842051473,0.1228181617179942],[-0.36231096362517906,0.8151382374856779,-0.45197391454124475,-0.23519611965784937],[0.0,0.0,0.0,1.0]],"scene":[[-0.000568689225428569,0.0004895884652276324,-0.0006609808617482853,0.0005071209344802359],[0.0007928549323515153,0.0005402415941793496,-0.00028199304275891205,0.0006604292720168958],[0.00021902881346372785,-0.0006844283414898939,-0.000695402203216286,0.0010399860486145344],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0007341258304739719,-0.0008953647033002791,0.00041273599733948727],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A plane touches a dome 1e-5 from its rim. Two arms of the touch reach the
/// rim before they leave its zone, with an overlap 3e-8 deep between them. The
/// faces about each arm leave it 1.6e-3 apart and bend the other way: read past
/// the lens, or by their bend alone, both sides of the dome came out above the
/// plane, and no region could be told from another.
#[test]
fn faces_that_end_within_a_thin_lens_are_ordered_inside_it() {
    passes(
        r#"{"cell":{"a":"P","b":"W","config":"V"},"seed":1,"index":10111194,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.8967061196047063,0.2280061598234169,0.37938282268185036,-0.0843146455421997],[-0.4218798923343242,0.18092757165143447,0.8884157643019928,-2.0726457523000628],[0.1339234539109893,-0.9567018369894005,0.25843007486292613,0.7807399269253815],[0.0,0.0,0.0,1.0]],"scene":[[0.00010095775775865495,0.00008725062611181389,-0.0009910574450512147,0.00019608217966253472],[-0.000464205892014167,0.0008851971001673888,0.000030642840510915813,-0.0025301075389170704],[0.0008799547834790584,0.0004569610728479422,0.00012986976913039217,-0.0012438704706720213],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.00010584679544815015,-0.0030264251012663253,-0.00230373676936602],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A pipe and a ball cross where they touch, at the ball's pole: the loop
/// beyond the pole came back twice from marching, both copies were taken as
/// an empty lens, and nothing parted the faces.
#[test]
fn a_figure_of_eight_through_a_pole_has_each_loop_once() {
    passes(
        r#"{"cell":{"a":"Y","b":"S","config":"V"},"seed":1,"index":14130,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.053842736054781494,-0.051526314299068544,-0.9972191327430941,-0.1994438265741778],[-0.7204680352101587,0.6894721234026092,-0.07452517219779674,-0.014905034097554976],[0.6913948003959453,0.7224771484174786,3.132825383310984e-9,1.0610613869604992],[0.0,0.0,0.0,1.0]],"scene":[[0.12183388686199118,-0.7783821374611885,-0.615855301262765,-2.852096620436725],[0.9873555194918061,0.031645202464776805,0.15533080599169297,-2.240784648517238],[-0.10141785908391687,-0.6269926867534539,0.7723953577129526,2.6388797681441023],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Pole":5e-9}},"aligned":true,"shift":0.0,"contact":[-3.4293736747473247,-0.8916073131639444,3.2810035780390496],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A frustum through a ring's side: one of its two loops was given twice and
/// the other run round three times in one curve.
#[test]
fn a_frustum_through_a_ring_meets_it_in_two_loops() {
    passes(
        r#"{"cell":{"a":"F","b":"T","config":"X"},"seed":1,"index":10116234,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.8915563248112084,-0.3361627852975177,0.30351589986382316,0.0010094762384627032],[0.2955123192823807,0.9396119015213794,0.17263239461852453,-0.00018878140746653171],[-0.3432197384205628,-0.06421881578161281,0.9370571780089665,-0.8816070901593971],[0.0,0.0,0.0,1.0]],"scene":[[0.4064630034869994,-0.15577555632308532,-0.9002898437995182,-0.5302185151336984],[-0.6067509097380848,-0.7827328887027374,-0.1385011136239515,-2.0460920849863453],[-0.683111382080795,0.6025472603832014,-0.41266892138415817,1.4082880448758797],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}
