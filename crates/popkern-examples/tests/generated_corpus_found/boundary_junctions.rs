//! Pinned scenes of record ends at face-boundary junctions: an end on
//! one operand's boundary edge kept off the other operand's junctions
//! nearby.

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
