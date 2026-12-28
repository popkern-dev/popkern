//! Pinned scenes of record ends at face-boundary junctions: an end on
//! one operand's boundary edge kept off the other operand's junctions
//! nearby.

use super::generated_corpus::scene::Scene;
use super::passes;

/// Failed at 0e00e593 (W3 V cells, tangency design §4.8): a cylinder and a frustum a thousandth across, A's seam passing B's rim 1.6e-5 off; the clip's end refinement asked A's boundary first and dragged both records ending at B's rim pierce onto the seam's pierces 1.9e-5 and 5.4e-5 away (one off B's face), and the walk dropped them as grazes (`clip_endpoint_refine`: the nearer of the two faces' junctions).
#[test]
fn a_seam_passing_a_rim_keeps_the_records_on_the_rim_pierce() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"V"},"seed":1,"index":10116234,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.8786776923474384,0.02175520311131477,0.476919515336252,0.14734929290841348],[0.16693448085234833,-0.949902929195906,-0.26422964293885465,-0.30951255893519114],[0.44727887505843267,0.3117870046083113,-0.8382902073171556,0.4160878458174818],[0.0,0.0,0.0,1.0]],"scene":[[-0.00019521720172968937,0.0005583357327099852,-0.0008063196969738702,-0.0005765021684618761],[-0.00012299287541996768,0.0008017103134072905,0.0005849216408821891,-0.0020784574290143],[0.0009730174699072767,0.00021335834400273263,-0.00008783632676548792,0.0021594024201553523],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":10.0,"rung":{"offset":10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0013412531094501837,-0.0012069184194864646,0.0030300111859358683],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed with the vertex table's foot alone deciding a record's split
/// at a pave (W3 V cells, tangency design §4.8): a sphere crossing a
/// block domed by a bicubic sheet at their touch; the foot, measured to
/// the table's anchor,
/// lay 2.1e-6 from the graph node the pave found within the tolerance,
/// and the union's edge ended that far off its vertex
/// (`graph_split_node`: the nearer of the foot and a closest-point
/// search splits).
#[test]
fn a_pave_splits_its_record_at_the_point_nearest_its_node() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":10090003,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.6376943165683445,0.16268196495410442,0.7529146943014884,0.7656263127041572],[-0.5793281661307904,0.7454833539735719,0.3295958811572889,0.21160835227467162],[-0.5076660659764128,-0.6463661092809445,0.5696367423446688,0.1919811874615851],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[0.4347128742552636,0.36911947774329024,1.2785834067855126],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 72b712e4 (W3 E cells): a cylinder two tolerances into a
/// cone's rim crosses the cone's cap along a lens 1.78e-6 deep between
/// two crossings of the rim; the trim and the tuned polygon abstain
/// there, and the rim's side test refused a midpoint under two
/// tolerances off the edge, so the cap lost its piece of the ellipse
/// and every operation's loop broke (`same_edge_side_verdict` decides
/// past the linear reach).
#[test]
fn a_lens_past_the_tolerance_inside_a_rim_keeps_its_piece_of_the_cap() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"E"},"seed":1,"index":10114217,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.14248136680837176,0.2860125320889889,-0.9475736866336376,-1.0667106599481317],[0.9034108520285923,0.35357131733049263,0.24256165401430005,-1.773564995812721],[0.40441054950308986,-0.8906088676008257,-0.2080095007478833,0.17872543888561487],[0.0,0.0,0.0,1.0]],"scene":[[0.8943736417031719,0.28353511484408744,0.34598212045849464,2.861875337770308],[-0.2598357875469849,0.9588845404445574,-0.11413063395192415,1.8108831191838908],[-0.36411694898266445,0.01217689397096526,0.9312736282730095,1.7831754350472586],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[2.964840819802648,0.758682353796206,2.1761928014761494],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at 2e5edf2e (W3 X3 cells, PK-1298): three bodies at a
/// thousand across round a torus; the torus face's chart cell chorded
/// each boundary pcurve in 32 steps, a chord standing 0.04 off its edge
/// in space, so the clip window of a record crossing that edge began
/// on the chord past the edge's vertex and the piece's end dangled
/// there (`ChartCell::polish_crossing` moves a window end onto the
/// pcurve).
#[test]
fn a_record_crossing_a_torus_face_edge_ends_at_the_edge_not_its_chord() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"X3"},"seed":1,"index":10096054,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[0.1777332899230718,-0.22668759273919403,0.9576134987306888,0.7003046659136851],[-0.887500862112099,-0.4573341602534753,0.05645959276801077,0.548974495703655],[0.4251506761177764,-0.859917554864045,-0.2824689388822066,-0.587161161411709],[0.0,0.0,0.0,1.0]],"scene":[[-420.49204189577216,-896.9178748496381,136.83847586674239,1030.1633093936182],[-856.6394776804503,442.1636181539349,265.81975107276463,1652.0202434641576],[-298.92348181715255,-5.446150588262421,-954.2615424830241,-1166.5839593828448],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.9060042497710766,0.3855310929704681,0.1747056832210827,0.5721264612626777],[-0.1801940990703606,-0.022165994397470634,0.9833812868631335,-0.7987269441770478],[0.3829965875265341,-0.9224285582338438,0.0493879428369147,-0.07646574710674447],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at 2e5edf2e (W3 X3 cells, PK-1298): a torus patch capped by
/// a plane in a hole, three bodies at a thousand across; the torus
/// face's chart cell chained its outer loop only, so a record crossing
/// the hole between two points of its rim (dipping 9 past the cap's
/// plane) kept one window across it and the walk met an orbit of the
/// record alone (`chart_cell_ring`: holes are rings of the cell).
#[test]
fn a_record_crossing_a_torus_faces_hole_is_clipped_at_its_rim() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"X3"},"seed":1,"index":2018,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.25919227408343287,-0.5434467488162567,-0.7984265753696449,-0.30273449298407296],[-0.7997422602239463,0.5842550221002217,-0.13805211466168493,0.1699239487589843],[0.5415087093180981,0.6027534324677959,-0.5860517190324911,1.0918861316504387],[0.0,0.0,0.0,1.0]],"scene":[[289.02364640891955,-289.4167783490937,-912.5257586646655,2672.94897043028],[-957.2555899953009,-98.59528509387083,-271.92040228715257,-2526.217946642134],[-11.272410533706257,952.1118096984671,-305.5421977296584,677.5442765372102],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.48513591517171983,0.8482399712373757,0.21244315711670653,0.9786657469508184],[0.7209516644126489,-0.5254824051593023,0.45177089265315223,-0.5489009242250668],[0.4948452701513159,-0.0660090377388644,-0.8664704066185183,-0.010548305443284],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at 1ea0908a (W3 X3 cells, PK-1298): a cylinder and a cone, a
/// thousandth across, with a third body; the cone's record on the
/// cylinder's cap grazes the cap's rim, and the crossing hull dropped
/// the span before the graze, so the record split there dangled and the partition
/// declined it half registered (`clip_hull_ends`: an end span read
/// inside the face joins the hull).
#[test]
fn a_record_grazing_a_face_edge_keeps_its_span_before_the_graze() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"X3"},"seed":1,"index":10097065,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.9611178742334594,0.13882159095153226,0.23870692850154468,0.009465230112080128],[-0.25537599631359087,0.11799056903981477,0.9596151969016026,0.1319314773450304],[0.10505014200750475,-0.98326333782123,0.14885454699422832,1.4557025411239182],[0.0,0.0,0.0,1.0]],"scene":[[0.0003940541087134355,-0.0007430281001778978,0.0005409534192073144,0.0013370503531600032],[-0.0007367976938167282,-0.0006072229782277483,-0.000297337204363286,0.0029795801667336697],[0.0005494092443638088,-0.0002814062846815039,-0.0007867401001279529,0.0021660693774338373],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.9355005619719822,-0.245523550903971,0.25408046855594923,-0.8915626192424952],[0.3302033286245181,0.8633979617044073,-0.3814573652322935,-0.7959698637503978],[-0.12571579182980164,0.4407517959988139,0.8887819721441395,0.14912383477639257],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// A closed march whose closure gap holds a chart seam is closed before
/// it is split at seam jumps: the gap (3.5e-5 at a thousandth across)
/// held the third cone's seam and an edge crossing, the closed-trace
/// rejoin read the jump there as a seed on the seam, no record covered
/// the gap and a record end dangled 3e-5 short of the edge
/// (HalfRegisteredRecords; failing at 0e4f1c72).
#[test]
fn a_closed_record_whose_closure_gap_holds_a_seam_keeps_its_edge_crossing() {
    passes(
        r#"{"cell":{"a":"C","b":"C","config":"X3"},"seed":1,"index":1009,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.2076408463731636,0.8679201095501718,0.45122052519345146,-0.22152693121508138],[0.5830719524419541,0.2605609216788729,-0.7695031542296524,-0.0005543336926242429],[-0.7854376978430334,0.4228743188374935,-0.4519567825298805,-1.3768198818320765],[0.0,0.0,0.0,1.0]],"scene":[[-0.00033109028768944684,-0.0001356775589570107,-0.000933793778836198,-0.0013676688526539848],[-0.0004758967868245361,-0.0008305209033309152,0.0002894084957641755,0.0021488875611976603],[-0.0008148014909705319,0.0005402098010272191,0.00021040889046409472,0.0021332900153697406],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[-0.22935453518587168,-0.10649576435584512,-0.967499431195666,-0.39555640059197483],[-0.31699800778364173,-0.9316312501519781,0.17769489807381825,0.3568180835740086],[-0.9202764585986511,0.34745052297345413,0.17991490720504033,-0.1676884997377228],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at ed27e923 (W3 X3 cells, PK-1298): a ball against a block
/// domed by a bicubic sheet, a thousand across. The block's walls meet
/// the dome along its boundary rows as fitted curves, their 7e-7 sag
/// scaled with the body to edges 9e-4 tolerant. The seeding Newton
/// read its advancing plane along the chart normals' cross product,
/// 4e12 long at that scale, so no seed converged near two of the
/// ball's four arcs across the dome; with them found, the ball's hits
/// on the tolerant edges, refined onto both faces, lay 5e-4 off the
/// edge curves, and the edges were not split there (the hit's own edge
/// tested within its tolerance, `graph_paves::edge_tolerance`).
#[test]
fn a_ball_across_a_domed_block_splits_its_tolerant_edges_at_the_hits() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"X3"},"seed":1,"index":2018,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.8315704170364769,-0.06446003761422417,0.5516661536296686,-0.12859938395758586],[0.11814047859263635,-0.9499857188171311,-0.28908469582702145,0.0808597738952544],[0.5427093778696691,0.3055683844809072,-0.782364680681615,0.10503496979371396],[0.0,0.0,0.0,1.0]],"scene":[[-832.4712482171966,-153.10401056902887,-532.4948664911063,-754.2980758779274],[184.24055750961162,829.882677966903,-526.6404444960805,-849.0912642818182],[522.5390299874738,-536.5201792646392,-662.6455005367422,-928.4405815212971],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed with the tolerant edges split at their hits (W3 X3 cells,
/// PK-1298): the second ball of scene 872 against the domed block. Its
/// record on the block's wall ended at the wall's tolerant edge, whose
/// curve lies off the dome, while its vertex sat where ball, wall and
/// dome meet, 4.6e-4 further along the record's circle; record
/// insertion dragged the end control point there and the circle bent
/// 6.2e-5 off the ball, so validation declined every operation (the end
/// moves along the record, `record_end_retrim`).
#[test]
fn a_record_end_short_of_its_vertex_moves_along_its_circle() {
    b_and_third_serve(
        r#"{"cell":{"a":"S","b":"W","config":"X3"},"seed":1,"index":2018,"variant_a":1,"variant_b":0,"b_scale":1.0,"place_b":[[0.8315704170364769,-0.06446003761422417,0.5516661536296686,-0.12859938395758586],[0.11814047859263635,-0.9499857188171311,-0.28908469582702145,0.0808597738952544],[0.5427093778696691,0.3055683844809072,-0.782364680681615,0.10503496979371396],[0.0,0.0,0.0,1.0]],"scene":[[-832.4712482171966,-153.10401056902887,-532.4948664911063,-754.2980758779274],[184.24055750961162,829.882677966903,-526.6404444960805,-849.0912642818182],[522.5390299874738,-536.5201792646392,-662.6455005367422,-928.4405815212971],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[0.8476840493126698,0.1287010185164442,-0.5146530874032583,0.9016137329886909],[0.1200007051971868,-0.9914990107545864,-0.05029455661256575,-0.15878609449025444],[-0.5167509877039945,-0.01912484001257538,-0.8559221093075231,0.19093203376268875],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// B and the third body of a three-body scene, every operation served
/// and valid.
fn b_and_third_serve(json: &str) {
    let scene: super::generated_corpus::scene::Scene =
        serde_json::from_str(json).expect("a scene descriptor");
    // The size box holds the scene (`Scene::box_exponent`).
    let probe = scene.box_exponent().max(0);
    popkern_core::resolution::with_scale(probe, || b_and_third_serve_placed(&scene));
}

fn b_and_third_serve_placed(scene: &super::generated_corpus::scene::Scene) {
    let placed = super::generated_corpus::scene::place(scene);
    let sim = popkern_core::geometry::Transform3 {
        matrix: scene.scene,
    };
    let third = scene.third.as_ref().expect("a third body");
    let (body_c, _) = super::generated_corpus::three::third_body(scene.cell.a, third, &sim);
    for op in [
        popkern_bool::BoolOperation::Union,
        popkern_bool::BoolOperation::Intersection,
        popkern_bool::BoolOperation::Subtraction,
    ] {
        let body = popkern_bool::boolean(op, placed.b.clone(), body_c.clone())
            .unwrap_or_else(|e| panic!("{op:?}: {e}"));
        let issues = body.validate_all();
        assert!(issues.is_empty(), "{op:?}: {issues:?}");
    }
}

/// Failed with the tolerant edges split at their hits and record ends
/// moved along themselves (W3 X3 cells, PK-1298): a cylinder across
/// the domed block, a thousand across. Its record on a wall ended
/// where it crossed the wall's tolerant edge curve, 7e-4 off the dome:
/// at the shallow crossing that lay 1.5e-3 along the record from where
/// cylinder, wall and dome meet, the edge's hit and the record on the
/// dome ended there, and the wall's record dangled (the clip end's
/// junction refined onto the three surfaces, `clip_endpoint_refine`).
#[test]
fn a_record_crossing_a_tolerant_edge_ends_on_the_three_surfaces() {
    passes(
        r#"{"cell":{"a":"Y","b":"W","config":"X3"},"seed":1,"index":2018,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.6868521803891743,0.7120741526830652,-0.1455489037242532,0.7568875853984375],[0.36284741322152847,0.16244042872998876,-0.9175809838005923,1.4421084566999203],[-0.6297426752357526,-0.683054542620655,-0.369946826979507,-1.3345026946357597],[0.0,0.0,0.0,1.0]],"scene":[[932.7809006868972,39.65741909295639,358.25560766668633,-1033.6445570726455],[359.8269636657197,-160.5796367421084,-919.0966959373106,-1656.340790349682],[21.07955248220239,986.2258713776769,-164.05542689131607,-1296.1344168918683],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at ed27e923 (W3 X3 cells, PK-1298): scene 119's second and
/// third bodies, two cones a thousand across meeting in one closed curve
/// 1201 long. The march ramps its step up from a fraction of the
/// tolerance, so its first twenty samples stayed inside the orbit
/// guard's near band and counted as a return to the start; coming back
/// round, the guard ended both directions 0.19 short of closing, 0.38
/// apart with nothing between, and the loop broke (a return counts once
/// the trace has left the band, `marching`).
#[test]
fn a_long_closed_record_between_two_cones_closes() {
    b_and_third_serve(
        r#"{"cell":{"a":"C","b":"C","config":"X3"},"seed":1,"index":10115235,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.4224478834857541,0.6316406211271263,-0.6500522375013759,-0.5363790872790155],[0.8682051053497523,0.07602466744424585,-0.4903469638782503,0.0025178722295998387],[-0.2603030556544286,-0.7715247084067565,-0.5805100718633891,-0.6491139350402367],[0.0,0.0,0.0,1.0]],"scene":[[519.0363981434459,-334.31761017000485,-786.6593627056727,1231.1841086834745],[209.68627348315817,-842.4111701848244,496.3618509319396,-209.857647599339],[-828.6331420568602,-422.58153754991656,-367.1402456921932,-1271.1660728799425],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":0.0,"rung":{"offset":0.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.9223599439627453,0.3722696775037833,-0.10328320765870255,0.06362236877251748],[-0.2586937655823987,0.39658800528521626,-0.8807925350005485,0.02257316202893544],[-0.2869314716475704,0.8391264751365688,0.46210073501676785,0.5569524098199725],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at cfe01f54 (W3 X3 cells, PK-1305): three bodies a thousandth
/// across round a torus; a plane cut the tube in a loop winding once
/// round it, authored on v in [-0.8, 5.5], and a torus face on the half
/// tube v in [π, 2π] met it on one crossing only (the other lay on the
/// loop's stretch below v = 0, a v period off), so the face dropped its
/// piece, the neighbouring face's record dangled at their shared edge and
/// the union's loop broke (a v-periodic chart's trims are read by whole v
/// periods too).
#[test]
fn a_loop_winding_round_a_torus_tube_keeps_its_piece_of_a_half_tube_face() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"X3"},"seed":1,"index":10091009,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[0.88476346751032,0.31441941461658407,0.34399714863829833,-0.8340348412257499],[0.4207993002669589,-0.2217235080930242,-0.8796400598277458,0.011019084201295382],[-0.20030365811425588,0.9230271489350068,-0.328480329509942,0.6314498539926506],[0.0,0.0,0.0,1.0]],"scene":[[0.00030273180011440424,0.0006950613090746032,0.000652106765665709,0.00037062684766087984],[-0.0001523604799945914,-0.000640119708686622,0.0007530159644302186,-0.002382466475403916],[0.0009408186548614513,-0.000327317178251392,-0.00008788471702313339,0.0008343536365230842],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[-0.3479333380817823,-0.5643729606211703,0.7486157582972477,0.58314497067619],[-0.26579634291654586,-0.706362219779699,-0.6560523748604881,-0.05413571696770503],[0.89905210991547,-0.42724182354679563,0.09575869604871756,0.6791416805992937],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at cfe01f54 (W3 X3 cells, PK-1306): three blocks a thousandth
/// across; the union of the first two has a face with a narrow neck, a
/// vertex 6.2e-5 from the edge across it, and the third block's plane
/// crosses the neck's near edge 4.4e-5 from that vertex. The record of
/// that face ending there was taken for a dead end and its node pulled
/// onto the edge across the neck, 8.6e-5 away; the face's walk carried
/// the records beside it as a slit and the union's loop broke. No record
/// ends off the edge it was cut at now, and nothing moves an end.
#[test]
fn a_record_ending_on_one_side_of_a_narrow_neck_keeps_off_the_other() {
    passes(
        r#"{"cell":{"a":"P","b":"P","config":"X3"},"seed":1,"index":10116234,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.5308753763070561,0.42949109183992185,-0.7305537193533365,1.0529276957525577],[-0.15929766738185838,0.8972684113137683,0.41174464322582915,1.8260912415885582],[0.832343431521833,-0.10220958902479926,0.5447546345960181,-0.19347794774128801],[0.0,0.0,0.0,1.0]],"scene":[[0.00042206293053278035,-0.000375597543561356,-0.0008250996109202553,-0.0023639452799163606],[0.0008087223797452566,0.0005672763989297149,0.0001554528858416718,0.0012187958314134448],[0.0004096718139794955,-0.0007328874214284281,0.0005431804786097707,0.0017708947438293593],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.9760236253622911,-0.21095209711229415,-0.05363856316658035,0.97864420760718],[0.20904786152127788,0.8398276183736321,0.5009875876808262,0.7196226539775732],[-0.06063723549132685,-0.5001887485147963,0.863790681549165,0.5432101899851776],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at cfe01f54 (W3 X3 cells, PK-1309): a cylinder and a cone
/// crossing (and a third block); the cone meets the cylinder's rim 0.05
/// rad before the rim circle's closure. The split's nearest-parameter
/// search sampled the closed rim, tied its two end samples (one point),
/// refined from t = 0 away from the hit and stopped at the vertex 0.065
/// off; the split declined its window, the piece kept no curve and served
/// as a chord 4.4e-4 off the cylinder, and A ∪ B failed its curve-surface
/// check (`graph_split_nearest`: a closed curve's other end is refined
/// too).
#[test]
fn a_rim_split_just_before_its_closure_keeps_its_arc() {
    passes(
        r#"{"cell":{"a":"Y","b":"C","config":"X3"},"seed":1,"index":10090000,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[0.4500054582939972,-0.5015341981330469,0.7388900700433395,1.0273977376417394],[-0.8914423637686003,-0.30153054413492686,0.3382452409603796,-0.4583626646041763],[0.053156369178679164,-0.8108901152787205,-0.5827792217975889,1.222340788494959],[0.0,0.0,0.0,1.0]],"scene":[[0.3295351572921968,0.8675815853731373,0.37243626680257785,0.00720439540366824],[0.2727070001745239,0.29019198925720663,-0.9172892136217223,-1.8921472968877877],[-0.9039012513345801,0.4038450223691992,-0.14096710872895676,0.17785587814017578],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.6819404316395161,-0.4176239797902678,0.600456042687097,-0.5113174553603107],[-0.5740905858570333,0.2030445020813958,0.7932168237026032,-0.6229746096176904],[-0.4531856649604432,-0.8856427844671102,-0.10128973983432298,1.063411677305307],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at 29c54511 (W3 V cells, PK-1311): two cylinders a thousandth
/// across crossing tangentially 4.3e-5 below A's top rim; B's wall meets
/// A's cap in a closed curve lying 7.9e-7 inside the rim between the
/// rim's two pierces of B's wall. The cap dropped it, the walls' records
/// ending at those pierces dead-ended on B's wall, its walk dropped them
/// as grazes and both classifiers declined every operation. The stretch
/// is kept as the rim it rides (`clip_boundary_coincident`), its ends
/// pinned to the junctions and left alone by the endpoint refinement
/// (negative control: refined, both ends land on one graze root and
/// the union declines again); union and common serve.
#[test]
fn a_cap_curve_riding_a_rim_within_the_tolerance_splits_the_other_wall() {
    use popkern_bool::{BoolOperation, boolean};
    let scene: Scene = serde_json::from_str(
        r#"{"cell":{"a":"Y","b":"Y","config":"V"},"seed":1,"index":10098072,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.7366026028259968,-0.6404294597810849,-0.21740909032162076,-0.3020776901929477],[0.6761822611377029,-0.703981758838194,-0.21722622527168808,-0.018393013513234857],[-0.013933959690994924,-0.30701757322275636,0.9516018361162084,1.9093310163684194],[0.0,0.0,0.0,1.0]],"scene":[[-0.0006714223883790566,-0.0007205422667380945,-0.00017323630747418978,-0.00013538120177755442],[0.00022382393282986915,0.000025678191560846386,-0.0009742912693700663,0.0026393036792666563],[0.0007064664347836587,-0.0006929354027051105,0.00014403369120443089,0.0012596088773656415],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0003094035858632285,0.0016029579998604031,0.0024230408772269603],"curve":[],"curve_closed":false,"third":null}"#,
    )
    .expect("a scene descriptor");
    let placed = super::generated_corpus::scene::place(&scene);
    let volume =
        |b: &popkern_core::topology::BRep| popkern_measure::body_volume(b).expect("a volume");
    let mut sum = 0.0;
    for op in [BoolOperation::Union, BoolOperation::Intersection] {
        let r = boolean(op, placed.a.clone(), placed.b.clone())
            .unwrap_or_else(|e| panic!("{op:?} declined: {e}"));
        assert!(r.validate_all().is_empty(), "{op:?} invalid");
        sum += volume(&r);
    }
    let operands = volume(&placed.a) + volume(&placed.b);
    assert!(
        (sum - operands).abs() <= 1.0e-3 * operands,
        "union and common {sum:e} against the operands {operands:e}"
    );
}

/// The same two cylinders half a resolution apart (PK-1315): the
/// differences are left a neck thinner than the resolution beside the rim,
/// and decline non-manifold; union and common serve.
#[test]
fn a_neck_under_the_resolution_beside_a_rim_is_a_touch() {
    passes(
        r#"{"cell":{"a":"Y","b":"Y","config":"V"},"seed":1,"index":10098072,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.7366026028259968,-0.6404294597810849,-0.21740909032162076,-0.30172781963099127],[0.6761822611377029,-0.703981758838194,-0.21722622527168808,-0.018743178602694588],[-0.013933959690994924,-0.30701757322275636,0.9516018361162084,1.9093310163684194],[0.0,0.0,0.0,1.0]],"scene":[[-0.0006714223883790566,-0.0007205422667380945,-0.00017323630747418978,-0.00013538120177755442],[0.00022382393282986915,0.000025678191560846386,-0.0009742912693700663,0.0026393036792666563],[0.0007064664347836587,-0.0006929354027051105,0.00014403369120443089,0.0012596088773656415],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.5,"rung":{"offset":0.5,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.0003094035858632285,0.0016029579998604031,0.0024230408772269603],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
