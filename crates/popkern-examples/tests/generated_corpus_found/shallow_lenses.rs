//! Pinned lenses an operand crosses shallowly, inside both faces: the
//! intersector's seeding must reach them and its march must follow
//! their tips.

use super::passes;

/// Failed at e9ca09c1 (W3 E cells): a cone 1e-2 into a cylinder of
/// radius 0.8 across its seam crosses it in a closed loop inside both
/// faces. The seeding culled patch pairs by boxes of nets lying inside
/// their surfaces (the cone's began at x = 0.830 where it reaches
/// 0.777), no candidate survived, the pair met in no curve and the
/// common declined as empty (`intersection/analytic_patch_box.rs`).
#[test]
fn a_lens_inside_a_cylinder_and_a_cone_is_seeded() {
    passes(
        r#"{"cell":{"a":"Y","b":"F","config":"E"},"seed":1,"index":10096063,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.9213797345783237,0.25296107879532026,-0.2950763923513458,1.6499949012303694],[-0.0241385416170124,0.720498134107758,0.6930366293031296,0.19504796311779396],[0.3879132835015854,0.6456726193373445,-0.6577462680403983,-0.08131119283498212],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-10000.0,"rung":{"offset":-10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.7999693520926641,-0.0070025504242261505,0.1182562536417664],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at e9ca09c1 (W3 E cells): a cone and a frustum a thousand
/// across, ten tolerances into each other, cross in a lens met at a
/// shallow angle. The march stepped by the surfaces' curvature sum,
/// which bounds the curve's only where they meet steeply; B - A left a
/// vertex of valence one (`adaptive_step::curve_curvature`).
#[test]
fn a_long_lens_between_two_cones_keeps_its_tips() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"E"},"seed":1,"index":10092019,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.8777135402090468,0.08130774615352557,0.47223721978380323,-2.0441619292927204],[-0.4696628643763622,-0.3414642416258814,-0.8141369451859144,0.5381436575078544],[0.09505648404760803,-0.9363713056828983,0.33789501732670063,-1.2250903782117548],[0.0,0.0,0.0,1.0]],"scene":[[-130.65466788004892,789.2107756497235,-600.0630878162032,2594.5270656033176],[-415.8564005340005,505.80820695022356,755.7919766157256,387.36328521465066],[899.9960066000623,348.28782548369753,262.1121491342561,808.7810502063672],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":-1000.0,"rung":{"offset":-1000.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[3563.8760499418204,-15.290689810109257,-664.5312136778949],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// TY-I 4301: a cylinder pokes two tolerances out of a torus. The contact
/// search found the lens, and a curve off the trims a third of a unit away
/// counted as having met it; its seeds were then refused as both surfaces
/// are analytic. The difference was served empty.
#[test]
fn a_lens_is_met_only_by_a_curve_through_it() {
    passes(
        r#"{"cell":{"a":"T","b":"Y","config":"I"},"seed":1,"index":10104130,"variant_a":2,"variant_b":0,"b_scale":0.3988483968045299,"place_b":[[0.5032731427612103,0.03430567312110705,-0.8634461561481195,-0.6323437304309248],[-0.8074457038010572,-0.3372600567174958,-0.48403211624449827,1.1590977825830115],[-0.3078109471550198,0.9407862535850635,-0.14203396029439674,-0.022481921719964437],[0.0,0.0,0.0,1.0]],"scene":[[0.9733165887906078,0.1263943465741431,0.1915183728499963,0.20165525688591046],[-0.18419088015527013,0.9281049572077156,0.3235659253909339,2.806741118631267],[-0.13685224752499214,-0.3502080204115261,0.9266206369312084,0.08623152585259675],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-2.0,"rung":{"offset":-2.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-0.18901923832329026,3.685852930844489,-0.202968000746087],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// SL-E 14476: a ball two tolerances into a rounded block across a round's
/// edge, which dips in by less than one: no pierce was reported, the two
/// records meeting on the edge dangled, and the common was served empty.
#[test]
fn records_meeting_on_an_edge_witness_its_crossing() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"E"},"seed":1,"index":10094036,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.39303205636656247,0.4750240774117923,0.7873232681353616,-1.1878619876235001],[-0.7106697571396297,-0.38641361970885174,0.587905613845116,0.8148571805902007],[0.5835017557431776,-0.7905925881151291,0.18571230616749823,-2.0444252499023112],[0.0,0.0,0.0,1.0]],"scene":[[-0.0007479522530778679,0.00004488348879273119,-0.0006622332667191628,-0.00004104284686081261],[0.00041452985135305854,0.0008108040851649204,-0.0004132332728823856,-0.00029596881147715947],[0.0005183940870158072,-0.0005835942151132666,-0.000625048288241299,-0.0005947444916766838],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-2.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0009711395793146511,0.00022622662161358558,-0.0007538000348077578],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// YT-X3 4394: the records of an edge's two faces meet 1e-6 short of its end,
/// the edge on the third face from there on. A vertex placed there beside the
/// end's own left fins no order could tell apart.
#[test]
fn a_crossing_running_into_an_edges_end_is_its_vertex() {
    passes(
        r#"{"cell":{"a":"Y","b":"T","config":"X3"},"seed":1,"index":1009,"variant_a":2,"variant_b":1,"b_scale":1.0,"place_b":[[-0.17578581179887556,0.9657958609168913,0.19062450893316707,0.9743925798186299],[-0.9352677151300481,-0.22427402575581423,0.27381647577656776,-1.2633830397145747],[0.3072029449820259,-0.13015189743941946,0.9427018798046863,-0.6986026396778039],[0.0,0.0,0.0,1.0]],"scene":[[0.0007544314747623772,-0.000508536710610565,0.0004149982696942858,0.0027798675026407074],[0.0003439137408548624,0.0008447740316664235,0.0004099758215715547,-0.0005718973804177007],[-0.0005590675171560939,-0.00016657505630628832,0.0008122168810591649,0.002126376652058507],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.6599730372892645,-0.7508827962934781,-0.02471065117858945,-0.08001438196826194],[0.3993891422510585,0.378513563249986,-0.8349944882978345,-0.6273822578998742],[0.6363363128905553,0.5412046827830351,0.5497031819360039,-0.16257052061419142],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// FT-E 10117243: a frustum two tolerances into a torus at a thousandth of
/// a metre. The march round the lens ran two laps, its rim shorter than the
/// arc a return was believed after, and the common was served empty
/// (`marching_helpers::has_gone_round`).
#[test]
fn a_rim_shorter_than_its_closing_arc_is_one_lap() {
    passes(
        r#"{"cell":{"a":"F","b":"T","config":"E"},"seed":1,"index":10117243,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[-0.139608380755684,-0.07815024662118673,0.987118047133079,-1.5798969867648216],[0.7435297310788138,-0.6666483179876268,0.05237899508519422,-1.9160495288710662],[0.6539671543928202,0.741264162817356,0.1511767240617466,1.1749895367229877],[0.0,0.0,0.0,1.0]],"scene":[[-0.0009136776614985501,-0.00037988972571004984,0.00014448850189023428,0.001900803711289279],[-0.00036263713764284164,0.0006014206217297281,-0.0007118901194429054,-0.0015956871695982763],[0.00018354137757123823,-0.0007028349963242941,-0.0006872667099904386,-0.0026570904687093816],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-2.0,"rung":{"offset":-2.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.0029588979823112066,-0.0014576597929061984,-0.002362018450009911],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// PT-I 473: a ring a kilometre across pokes 5e-7 out of a box. The section's
/// ends stood 2.3e-6 apart, the open record was dropped as a graze, and one
/// difference was served empty (`plane_torus_spiric_frame.rs`).
#[test]
fn a_lens_on_a_ring_a_kilometre_across_is_closed() {
    passes(
        r#"{"cell":{"a":"P","b":"T","config":"I"},"seed":1,"index":10115229,"variant_a":2,"variant_b":0,"b_scale":0.226309049388387,"place_b":[[-0.13474536638470702,0.7124270266629847,0.6886881862773528,-1.164892601878192],[0.7443516814050457,-0.38599122762053123,0.5449324238742603,0.7817696558962461],[0.6540521849419452,0.5860533285291826,-0.4782857257879787,-0.11730517271536993],[0.0,0.0,0.0,1.0]],"scene":[[797.1526746470131,536.484097330459,-277.0061851559199,232.5078209235354],[-592.9144227411493,782.2004590796824,-191.35027860200154,-1533.574785187499],[114.01798370714542,316.77634874948683,941.6223469439861,-2077.743815082856],[0.0,0.0,0.0,1.0]],"scale":1000.0,"offset":-50.0,"rung":{"offset":-50.0,"scale":1000.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[-193.7402786644609,95.889733977388,-1906.937401614626],"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// SW-V 832: a block less a ball leaves a lens 0.17 across and 5e-7 thick
/// beside the rest. The region check called it inside out from a reading ten
/// times what it encloses (`validation/material_sense.rs`).
#[test]
fn a_lens_thinner_than_its_reading_is_not_called_inside_out() {
    passes(
        r#"{"cell":{"a":"S","b":"W","config":"V"},"seed":1,"index":1019,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[-0.696686618793541,-0.663003372375854,0.2739603683240846,0.271623725583638],[-0.3612004975284636,-0.005756205735841055,-0.9324704106194025,-0.4868628996356168],[0.6198079991249015,-0.7485942788411967,-0.23546687645402453,0.026147445652797953],[0.0,0.0,0.0,1.0]],"scene":[[0.4938487429472296,0.02283383183616325,0.8692479710721901,2.929770391992836],[0.40228523765098145,0.8802423755423692,-0.25167428924627955,1.2064014101302938],[-0.7708955873901047,0.47397465799682204,0.4255208771837888,-2.2992526168536545],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":50.0,"rung":{"offset":50.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[3.1698350046559507,0.2668020258724476,-3.308966427222308],"curve":[],"curve_closed":false,"third":null}"#,
    );
}
