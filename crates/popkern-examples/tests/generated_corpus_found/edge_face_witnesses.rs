//! Pinned scenes of record ends on operand edges witnessed by an
//! edge-face hit (G4, design §5.2): each crossing of an edge with the
//! other operand's face found by the edge-face scan and placed in the
//! record end's vertex. One scene per mechanism, each failing without
//! it.

use super::passes;

/// Failed at c3005566 and fails with the plain uv box again (G4, cause
/// A): a sphere crossing a torus; the edge-face scan boxed a torus face
/// straddling its seam by the min and max of its uv points, the
/// complement of the face, rejected crossings on it, and the union's
/// loop broke at a record end with no hit
/// (`covering_parameter_range`: the shortest covering arc).
#[test]
fn a_torus_face_straddling_its_seam_witnesses_a_crossing_on_it() {
    passes(
        r#"{"cell":{"a":"S","b":"T","config":"X"},"seed":1,"index":10103117,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.5536330843524493,-0.2700559157256117,-0.7877564409714435,0.7351079930152793],[0.5727930248097013,-0.5631588596492443,0.5956175362830712,-0.3897175958637725],[-0.604482058161983,-0.7809749683441615,-0.1570972316117923,0.15130920232924047],[0.0,0.0,0.0,1.0]],"scene":[[0.0007811256197494299,-0.00034749333197258846,-0.0005187399641493391,0.00272216506986692],[0.00008185072288460935,0.0008806366256545171,-0.0004666686112425957,-0.00101846612663],[0.0006189856422683293,0.0003220675671197186,0.0007163304104079692,0.0009920631650155007],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at c3005566 and fails with lines solved on their own
/// directions again (G4, cause B): a filleted box crossing a cone; the
/// line arms read their bands in the parameter as lengths, and on a
/// direction not of unit length a cone's two crossings close together
/// were one tangent root and the union's loop broke
/// (`surface_curve_dispatch`: a line is solved on its unit direction).
#[test]
fn a_millimetre_line_edge_crossing_a_cone_finds_both_crossings() {
    passes(
        r#"{"cell":{"a":"C","b":"L","config":"X"},"seed":1,"index":10107153,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.4534684498309506,-0.2859713595175911,0.8441485334605372,-0.5917397869174301],[0.8752672500017883,-0.03579929321646072,-0.4823128151723828,1.1051636976021224],[0.16814757233520217,0.957569210104869,0.23406751542432272,-0.7225304340191148],[0.0,0.0,0.0,1.0]],"scene":[[0.00004485280275720494,0.0007626447315661713,0.000645260598130078,-0.0008238906271835576],[-0.000565611478365599,-0.0005130249726743043,0.0006456694455784717,0.0006760054476834788],[0.0008234512017271606,-0.000393926885128309,0.0004083500061799965,0.0008791565572668043],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at c3005566 and fails without the gap scan (G4, cause B): a
/// ball and two freeform blocks; a shallow crossing of an edge with a
/// ball lay outside the grid's Newton seeds' basins, and the
/// partition declined (`surface_curve_scan`: the signed gap scanned
/// along the kept segments).
#[test]
fn a_shallow_crossing_of_a_ball_outside_the_newton_basins_is_found() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"X3"},"seed":1,"index":10095046,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.9823669462898152,0.12448371175807477,-0.13949547786274583,0.3956993280763095],[-0.12558966344127798,0.9920818818062698,0.0008810382722735637,0.2998469722325981],[0.13850061109587128,0.01665368723926461,0.9902223161630963,-1.1781238252274326],[0.0,0.0,0.0,1.0]],"scene":[[0.0009037010788510185,0.0003717964926094544,-0.00021234812965226053,-0.00019602803939928882],[-0.0003745518177315497,0.0009267631532386215,0.000028652986462136822,0.0028713848874084924],[0.00020744950209026125,0.00005364164317501227,0.0009767739135542,0.002782480282621143],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[-0.8278508553522492,0.03003858032616999,0.5601434146578333,-0.22076757646456843],[-0.3874403100122259,-0.7527341469750743,-0.5322417779123858,-0.22977478694646528],[0.4056512880174048,-0.6576389493253083,0.6347897643000595,-0.6698163225966588],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at c3005566 (G4, cause B): a cylinder's ruling crossing a
/// revolved NURBS face twice at their tangent crossing; the grid found
/// one crossing, and the face's chart came out wound once round its
/// period (`surface_curve_scan` on a NURBS surface: the gap along the
/// normal at a foot projected from the last one).
#[test]
fn a_cylinder_ruling_crossing_a_revolved_nurbs_face_twice_finds_both() {
    passes(
        r#"{"cell":{"a":"Y","b":"R","config":"V"},"seed":1,"index":2019,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.44764655429559164,0.8121703696742274,-0.37415485169981827,-0.2907055573082251],[-0.8893205847607483,0.4480519062199975,-0.09142421371511664,-0.07174706555591859],[0.0933887570753823,0.3736693457535091,0.9228487200489904,0.406275531558113],[0.0,0.0,0.0,1.0]],"scene":[[0.9862929486875902,0.038980129676586504,-0.16033330552176336,2.211703343224678],[-0.13092149929877286,0.7762861236145538,-0.6166355611743869,1.254763701083884],[0.10042798609202533,0.6291743826427504,0.7707488669051767,1.7047170064718715],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-0.5,"rung":{"offset":-0.5,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.2103098924651046,1.4599308061102985,1.794311966619167],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at c3005566 and fails with the crossing zone capped again
/// (G4, cause C): a cone and a torus at their tangent crossing, an
/// edge within the tolerance of the other face over more than twenty
/// tolerances; the crossing's zone along the edge stopped at the cap,
/// the edge-face hit and a record's end on the edge stayed two
/// vertices, and the union's loop broke (`crossing_stretch`: the zone
/// is the measured stretch within the radius, bounded by the touch
/// patch).
#[test]
#[ignore = "known gap: PK-1474 a general body loses its contact beside a seam 1e-5 from the touch"]
fn a_rim_grazing_a_torus_near_a_tangent_crossing_keeps_its_vertex() {
    passes(
        r#"{"cell":{"a":"C","b":"T","config":"V"},"seed":1,"index":16144,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.4268758687628204,0.8699371158263202,0.24695426130312262,0.3959832202526601],[0.7948646626001683,0.49117721878507764,-0.3562795361736019,-0.7887364318651124],[-0.4312390993607931,0.04420807906185928,-0.9011539740400373,-0.6754266400910542],[0.0,0.0,0.0,1.0]],"scene":[[0.3205337318868795,0.9467632204851398,0.029958822728481133,1.6332091677175367],[-0.9295411867484463,0.3083034289588205,0.2022428684293311,1.20570441509238],[0.18223970165954573,-0.09267362099777933,0.9788770561772299,0.02255116961332737],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":9.999999999999999e-6}},"aligned":true,"shift":0.0,"contact":[2.3146152149170556,1.7965925670566416,-1.2411394157271687],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Passed at c3005566 and failed with the line arms on unit directions
/// alone (G4): a filleted box's line edge grazing a millimetre torus;
/// on a unit direction the monic quartic's values near the graze were
/// all under the root finder's absolute zero band, and the graze came
/// back as two crossings 3e-4 rad apart on the tube, the union's faces
/// self-intersecting (`line_torus`: bands relative to the torus's size
/// in the line's parameter).
#[test]
fn a_millimetre_line_grazing_a_torus_is_one_crossing() {
    passes(
        r#"{"cell":{"a":"T","b":"L","config":"X"},"seed":1,"index":10097063,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.6683236927704317,-0.7313291546518155,0.13601878266605189,-1.0026364230492097],[0.015765180932141465,0.16888640176311842,0.9855094329176579,0.38402896199260034],[-0.7437035032537298,0.6607836641865232,-0.10134124724100191,-0.413805928841611],[0.0,0.0,0.0,1.0]],"scene":[[0.00053657355511165,0.000270777328457928,0.0007992299158239967,-0.002883035193730108],[-0.0006395575087752467,-0.0004873787600481452,0.0005944982230613753,-0.0017560798173206994],[0.0005505043259812274,-0.0008301455189586463,-0.00008833688034357201,-0.0024729269496825365],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 86d99e93 and fails with the edge-face hit anchoring again
/// (G4, cause C's groups): a cone and a freeform dome, an edge grazing
/// a face at sin 6e-4; the hit and a record end 3.9e-4 along the edge
/// joined in
/// one vertex anchored at the hit, and the record's edge served with
/// its curve and trims 3.9e-4 apart (`anchor::least_growth`: a group
/// grown past the cap anchors at its member of least growth).
#[test]
fn a_record_end_along_a_grazing_edge_anchors_its_vertex() {
    passes(
        r#"{"cell":{"a":"C","b":"W","config":"V"},"seed":1,"index":10094042,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.688557458069762,0.4737514885592439,0.5490429436978573,0.14179694711289226],[-0.5288496722161014,0.18999712709399175,-0.8271753839984312,-0.3754820556207479],[-0.49619215142264206,-0.8599189605910142,0.11971938056404996,-1.7974642159189864],[0.0,0.0,0.0,1.0]],"scene":[[-0.18411358489088347,-0.011054246103376242,-0.9828428111868721,-1.402657068857583],[-0.7776616332225111,-0.6098973738193499,0.15253713522272794,-2.5127154806586574],[-0.6011194324527567,0.792403304543429,0.10369392883062079,-1.0404434014400579],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":2.0,"rung":{"offset":2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.17652534712816292,-2.2200610020093094,-2.3773766638706224],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 86d99e93 and fails with the edge-face hit anchoring again:
/// a closed NURBS tube and a freeform dome, a meeting of two records
/// 4.1e-5 along a grazing edge from its hit;
/// anchored at the hit, the record the hit did not lie on was split
/// off its curve and the union's loop broke.
#[test]
fn a_meeting_beside_a_grazing_hit_anchors_its_vertex() {
    passes(
        r#"{"cell":{"a":"Q","b":"W","config":"V"},"seed":1,"index":10099085,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.45745769344406817,0.8890283511840436,0.019001302582025606,2.0690334344951404],[0.5198755535381587,-0.28472056585360583,0.8053965533905615,-0.9984914861194203],[0.7214304315332323,-0.35855653692407213,-0.5924317195144018,0.3974926834227755],[0.0,0.0,0.0,1.0]],"scene":[[0.00012579843136700385,0.0003811169620099763,-0.0009159282809990571,0.0014701043148119455],[-0.0009919867405539214,0.00003742899076249276,-0.00012067053167906644,-0.0007116429163990396],[-0.000011707315269034791,0.0009237688736468597,0.00038277148123966065,-0.0024618991746042417],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-0.5,"rung":{"offset":-0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.001447150963861876,-0.0012299131740755266,-0.0032198880621231696],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// A rounded ball's edge crosses a third ball just past that one's seam. The
/// crossing was dropped for its name, 6 mm of a curve was read outside its
/// face, and five curves cut only one of their two faces.
#[test]
fn an_edge_crossing_a_ball_past_its_seam_is_a_witness() {
    passes(
        r#"{"cell":{"a":"B","b":"L","config":"X3"},"seed":1,"index":10108162,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.9718289144902374,-0.034190281372154505,-0.23319430872218916,-0.15024724154537433],[0.04923018141770842,0.9970444349903712,0.05898121643634564,0.3420835388195156],[0.23048850339725468,-0.068799849668618,0.9706398047098982,0.29995940118911574],[0.0,0.0,0.0,1.0]],"scene":[[0.528624698086142,0.16968223387338593,0.8317234324467917,1.1878187722009699],[0.35500257953745545,-0.9342083731462829,-0.03504117670866566,-2.7361077325976444],[0.7710571295922812,0.31378759543855916,-0.5540832499307295,-2.179107279454551],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[-0.7226236340941374,0.6423653002414227,0.25530747050239055,-0.06694878053829356],[-0.2219492578331984,0.13416955890226734,-0.9657831311486359,-0.5685092620573083],[-0.6546400617101542,-0.7545630195747189,0.045618407407619466,0.14353829563015777],[0.0,0.0,0.0,1.0]]}}"#,
    );
}
