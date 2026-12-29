//! Pinned touches whose tolerance band the intersector returned as a
//! curve: a small closed (or window-cut) loop round a definite touch,
//! the gap's critical point inside it within the tolerance
//! (`popkern_core::geometry::intersection::touch_ring`).

use super::passes;

/// Failed at ed681fde (W3 E cells, tangency design §4.8): two cones a
/// thousandth across, half a tolerance apart at their touch. The loop
/// round the touch split each cone off a disc a tolerance deep; the
/// union kept both and the general policy's glue could not order the
/// ring of their rims, and A - B left a disc behind.
#[test]
fn two_cones_a_thousandth_across_touching_glue_at_a_point() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"E"},"seed":1,"index":10091015,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[0.36436392976574283,-0.37321997772080534,0.8531973833268282,1.437454035423957],[0.7756828961346531,-0.38534526248310225,-0.4998250427159352,1.2198972889768234],[0.5153202609347144,0.84392883403277,0.14909443905883013,0.028717162412410978],[0.0,0.0,0.0,1.0]],"scene":[[-0.0002756649462613431,0.0004904197409608709,0.0008267389642919967,0.0028243718922031755],[-0.00010272517721816338,0.0008401082651657572,-0.0005326027044295581,-0.000810327782165114],[-0.0009557491173776871,-0.0002317468025152764,-0.00018120994496913727,-0.00019742334367187818],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0025422735338809484,0.0004302612625012621,-0.0001646964653877919],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ed681fde (W3 E cells, tangency design §4.8): a cylinder
/// and a ball a thousandth across, half a tolerance into each other. The
/// glued body's tangent faces read as crossing: the self-intersection
/// check met the touch's band as a curve inside both trims.
#[test]
fn a_cylinder_and_a_ball_a_thousandth_across_touching_glue_valid() {
    passes(
        r#"{"cell":{"a":"Y","b":"S","config":"E"},"seed":1,"index":10109171,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.875104274937379,0.11460957970652891,-0.4701671534952403,-1.2154583721795145],[0.481851477079271,-0.29640223402992927,0.8245998239743878,-1.1885469891946738],[-0.044851555411699544,-0.9481615684584351,-0.31460765736960605,-0.758924167734284],[0.0,0.0,0.0,1.0]],"scene":[[-0.00017530984854535425,-0.0005597161447397168,0.0008099285735919642,0.0006561855619328539],[0.0008661686278829217,0.0003033737299142903,0.0003971351005253858,-0.0015426177149124155],[-0.0004679939797416435,0.000771156415596473,0.0004316241624492059,-0.0029066467417428886],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0004548445321694189,-0.0025091284350228413,-0.0033978541419483438],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ed681fde (W3 I cells, tangency design §4.8): a torus inside
/// a box, half a tolerance into its face at the touch. A - B's cavity
/// touching the box's boundary at a point glued with its faces read as
/// crossing at the touch's band.
#[test]
fn a_torus_touching_a_box_from_inside_leaves_a_cavity_at_a_point() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"I"},"seed":1,"index":10100090,"variant_a":1,"variant_b":1,"b_scale":0.14817502936226024,"place_b":[[-0.5000405266224841,-0.8320098748433651,0.2402478717871122,0.024507241670304977],[0.4764493974308144,-0.49597106374413263,-0.7259536318638591,-0.73324348113622],[0.7231565829216537,-0.24854028263370379,0.6444162354297385,0.1930270326775701],[0.0,0.0,0.0,1.0]],"scene":[[-0.9237718117178866,-0.3382209175598285,-0.1795891165979756,-0.5383337395924466],[0.12807607174577906,-0.7148389202557826,0.6874604264492009,-1.9363072329853026],[-0.3608907864183064,0.6120554950431659,0.7036660509544582,-0.6048090582096743],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-0.5,"rung":{"offset":-0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.20039003260104987,-1.2251169485882245,-1.139587157571246],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ed681fde (W3 E cells, tangency design §4.8): a cylinder
/// resting on a rounded box's edge strip a thousandth across, half a
/// tolerance apart. The glue's own touch detection knew closed forms for
/// a plane or ball against a ball only and found nothing, and the
/// validator's cylinder-pair sampler read the touch's band as crossing
/// points (`BRep::glue_touching` searching contacts; `touch_ring::
/// points_in_touch_band`).
#[test]
fn a_cylinder_on_a_rounded_box_edge_a_thousandth_across_glues_at_a_point() {
    passes(
        r#"{"cell":{"a":"Y","b":"L","config":"E"},"seed":1,"index":10097064,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.42970372465692364,0.788926111978082,-0.43926108279144593,-1.7348205328209263],[-0.8671502984131614,0.22488409725066605,-0.44438440877883895,1.7746879506996054],[-0.2518036317806637,0.5718590146556227,0.7807510476324501,-0.17748016323743526],[0.0,0.0,0.0,1.0]],"scene":[[0.0007072895214821853,-0.0006341543988778954,0.0003123935517665442,0.0012895626840962874],[0.0002509447371869873,-0.00018789635062130435,-0.0009495902802268724,0.0016254100832180924],[0.0006608844616721256,0.0007500287726527637,0.000026240589043194124,0.001541770507257832],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00040792431309453114,0.0011106114162846327,0.0016046635059707908],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ed681fde (W3 E cells, tangency design §4.8): a cone
/// touching a frustum's side 2.4e-5 from its cap's rim, a thousandth
/// across. The cap's plane meets the cone 1.7e-6 outside the rim, in the
/// trim test's parametric boundary band, and the glued body failed as
/// self-intersecting: a boundary reading is confirmed in space
/// (`BRep::trim_reading_in_space`).
#[test]
fn a_cone_touching_a_frustum_beside_its_cap_rim_glues_at_a_point() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"E"},"seed":1,"index":10100105,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[-0.8877543167149187,-0.3126737369449091,0.33782748168101095,-0.958428214580437],[0.321171005359311,0.10501589431070754,0.9411805603913694,-0.6941014907184521],[-0.32975969806893873,0.9440374972250986,0.007193424946040909,1.0985911597803204],[0.0,0.0,0.0,1.0]],"scene":[[-0.0009541998239879095,0.00029900720369030177,9.868538024908116e-6,-0.0019799149118942825],[0.00029510277646663783,0.000935294453386809,0.000195291159005091,-0.001557474744425849],[0.00004916347448181696,0.0001892590225198696,-0.0009806956587910948,-0.0021783319510702216],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.0018379354265238082,-0.0014392915492012542,-0.0029886176305889195],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 97fc89e6 (W3 E cells, tangency design §4.8): two cones a
/// thousandth across, B half a tolerance into A, the touch 6e-6 from
/// both rims. B's rim rests on A's cone inside the touch's patch, and
/// the curve of A's cone and B's base plane runs along it, reading
/// inside A's cone and in the band of B's rim: the glued body failed as
/// self-intersecting. A point where a face meets another at its rim,
/// in the touch band of the face across the rim, is the touch
/// (`BRep::meets_across_boundary_in_touch_band`).
#[test]
fn two_cones_touching_beside_both_rims_glue_at_a_point() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"E"},"seed":1,"index":10106164,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.7414219975670058,-0.39084995399244177,0.545462863069391,-1.2902806906459303],[-0.3654714199437632,-0.4465285526495209,-0.8167269389906355,-1.4405007517595638],[0.5627824292993167,-0.804890405665784,0.18822160380553923,-0.0006333014687672621],[0.0,0.0,0.0,1.0]],"scene":[[-0.00042143371851566605,-0.0004963401588341464,0.0007589730348481115,-0.00033359407184290293],[0.00012152865999324863,-0.0008602863624425492,-0.0004951142892258436,-0.00005780012337828478],[0.0008986792562968748,-0.00011642088010258806,0.0004228732351164295,0.0022459068265808426],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.0006900849645552551,0.00026046978671402903,0.0008620654471717558],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 97fc89e6 (W3 E cells, tangency design §4.8): the mirror
/// of the cones beside both rims, A's rim resting on B's cone.
#[test]
fn two_cones_touching_beside_both_rims_mirrored_glue_at_a_point() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"E"},"seed":1,"index":10092022,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.3418122057022926,0.020701852205474495,0.9395402329587575,-0.5061101256089366],[0.7348536599781256,-0.6172995794895445,0.28094719713637484,1.7707062722684213],[0.5857939180716092,0.7864557600255047,0.1957876989828997,-0.49193858740476126],[0.0,0.0,0.0,1.0]],"scene":[[-0.00017916158254577797,-0.0008533905750960434,-0.0004895157338400241,-0.0020187190391982323],[0.0002603643476820839,-0.0005209545867298513,0.0008129063445571162,-0.0006851711682559048],[-0.0009487420797012092,0.00001818914243098202,0.0003155275285959217,0.0017076206780945419],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.001844416900160076,-0.002404675724810211,0.0023112453087781766],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A cone's rim beside a crossing goes through the other cone at two places a
/// thousand resolutions apart, never leaving it by one between: one touch,
/// which one arm of the crossing was cut at and the other was not.
#[test]
fn both_arms_that_cross_a_rims_touch_are_cut_at_it() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"V"},"seed":1,"index":10106150,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.5423417112123398,-0.3503141077390103,-0.7636396363457653,-1.4358968173298354],[-0.8150010293426515,-0.4401223136968274,-0.37691600013341175,-0.619521431100873],[-0.20405585129980924,0.8267843581643117,-0.5242030471536173,-2.6667343833154273],[0.0,0.0,0.0,1.0]],"scene":[[0.00006300913995788955,0.000349762554627986,0.000934717071450967,0.001865731699632118],[-0.0005622287235532866,0.0007862591368146436,-0.00025631120183701277,-0.0025286021116020145],[-0.0008245778984992317,-0.0005093748375760201,0.0002461880666299525,-0.00248818429057092],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.000613992229526788,-0.0014846126683788737,-0.0017464067120219011],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A cone's rim touches a ring's skin beside the edge the cone's wall and the
/// ring meet in: the wall and the skin are neighbours there, no contact.
#[test]
fn neighbours_beside_a_rims_touch_are_no_contact() {
    passes(
        r#"{"cell":{"a":"C","b":"T","config":"E"},"seed":1,"index":10109175,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.70697626804997,0.1191673400705148,-0.697125312605026,-2.405646956806679],[-0.26599206572044526,-0.9581332552986165,0.10596643838803912,-1.649466385490989],[-0.6553112065178703,0.2603455591159451,0.7090750400773524,-1.4640057853839354],[0.0,0.0,0.0,1.0]],"scene":[[0.0009935198435527086,0.0000731954535093851,-0.00008695255058108995,0.000985801608965498],[-0.00007497535854542221,0.000997033932759871,-0.00001737908330063656,0.002655865607423334],[0.00008542257358559824,0.000023785762778194103,0.0009960608522630897,0.0013993245029224716],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-10.0,"rung":{"offset":-10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00001440329466378162,0.0024523509884422615,0.0002204638912241925],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A frustum's rim dips a resolution and a half into a ring. The curve across
/// its cap, that deep inside the rim, was read half in and half out.
#[test]
fn a_curve_just_inside_a_rim_is_inside() {
    passes(
        r#"{"cell":{"a":"F","b":"R","config":"E"},"seed":1,"index":10099081,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.9183234215504452,-0.37341296088317505,-0.1313196637078563,1.1632181858842272],[-0.39027603255055476,0.7987722988947192,0.4578727256946451,1.1023048275010927],[-0.06608110053928173,0.4717261654423099,-0.8792654394371542,0.7034811186193468],[0.0,0.0,0.0,1.0]],"scene":[[-0.0003040745346511633,-0.000782947847350362,-0.0005427074218270033,0.001138878127370238],[0.0004520203105257232,0.00038289172194502005,-0.0008056497800770545,-0.0009595616852733162],[0.0008385799402853059,-0.0004902923593075991,0.0002374807069125426,0.002698605424829025],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-2.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00035281074160580525,-0.001305122285752235,0.003083359835438549],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A cone crosses a skin beside its rim, which goes a quarter of the
/// resolution past the skin: the crossing's thin wedge has no inside. The
/// union is a body, its base and the skin no crossing.
#[test]
fn a_rim_a_hair_past_a_skin_does_not_cross_it() {
    passes(
        r#"{"cell":{"a":"C","b":"W","config":"V"},"seed":1,"index":10090006,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.6402596647826111,-0.6011027157994104,0.47827093442005547,-2.3852987880407066],[-0.6811719986355491,-0.7320773860695373,-0.008210303310184911,-0.2071704457027354],[0.35506657112055773,-0.32052804224305753,-0.8781739601061529,-1.2839435322516946],[0.0,0.0,0.0,1.0]],"scene":[[0.0009933839971986854,0.00009820359305394944,-0.00005953392663731121,0.0017011859066159642],[-0.00010113270813050643,0.0009936969232524622,-0.00004835907427546898,-0.0020808550300169424],[0.000054409644878020084,0.00005405995773106765,0.000997054216938258,0.0021459717826725804],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0006722372214232458,-0.0020592204718441957,0.0009893451349223365],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Two swept walls touch, glued into one general body. Beside the touch an
/// edge of one stands on the other, and was read as going into it.
#[test]
fn an_edge_standing_on_a_wall_beside_a_touch_does_not_enter_it() {
    passes(
        r#"{"cell":{"a":"W","b":"W","config":"E"},"seed":1,"index":10095045,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.9479440570816173,-0.03982795536216688,0.31593638381059064,-1.7704266497185337],[0.16379618650515113,-0.7898453043891297,-0.5910289370418449,0.3275875515470628],[0.27308034336072845,0.6120115432784847,-0.7422054951048763,1.4796786698614068],[0.0,0.0,0.0,1.0]],"scene":[[-0.000839815473826837,0.00019400756171955913,0.0005070217312074868,-0.002173838718840492],[-0.0005164230591146379,2.4631465600871704e-6,-0.000856330051395899,-0.0011611916596804463],[-0.00016738337413161613,-0.0009809969413329767,0.00009812138991912245,-0.0007581982189314474],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.000815232878151714,-0.001098508257003401,-0.0009114034695980638],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
