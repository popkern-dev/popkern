//! Pinned scenes of trim residues (the spans of a record inside one
//! face's trim and outside the other's) and of the corners a face
//! meets a vertex at twice.

use super::passes;

/// Failed at 1ea0908a (W3 X3 cells, PK-1298): a cylinder and a curved
/// solid (L cell) with a third body; a record cut by the other face's
/// box inside its owner face left a residue from that end, which
/// dangled, and the three-body union served a face of zero signed area
/// (`clip_residue_reach`: such a residue is not emitted).
#[test]
fn a_residue_stopping_inside_its_owner_is_not_emitted() {
    passes(
        r#"{"cell":{"a":"Y","b":"L","config":"X3"},"seed":1,"index":10111190,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.886878905612845,-0.43904063039507857,0.1438371705827613,0.8672785933358648],[0.44199429492669273,0.7156740895990128,-0.5407879813095702,1.7307612113071573],[0.13448736011692003,0.5431886618283892,0.8287697072346851,-0.11001238380652678],[0.0,0.0,0.0,1.0]],"scene":[[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[-0.7134820010698781,-0.6129342223212683,-0.3394923758447967,0.6108867866753984],[-0.6690234175707689,0.7399246170782414,0.07013720684164264,0.6104110259090991],[0.20820927186667532,0.2771699842137329,-0.9379902445973028,-0.3139209504630538],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed with the residue reach read at the bare linear reach (W3 X3
/// cells, PK-1298): two cones and a third, a five-thousandth across; a
/// record cut three tolerances short of its owner's edge still
/// partitions the face, and dropping its residue left two faces of the
/// union-minus crossing (`clip_residue_reach`: the trim test's boundary
/// band).
#[test]
fn a_residue_three_tolerances_short_of_its_owners_edge_is_kept() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"X3"},"seed":1,"index":1009,"variant_a":1,"variant_b":2,"b_scale":1.0,"place_b":[[-0.0346498991682948,0.6926930960454454,-0.7203996524003896,-0.35349769856948876],[-0.3365685489445677,0.6706383286817794,0.6610339204339348,-0.2614830675671534],[0.9410212518051732,0.26536862435842856,0.20990115973271828,-1.4301427044120596],[0.0,0.0,0.0,1.0]],"scene":[[0.0009851515544783795,-0.0001291226252099894,0.00011315371124144922,0.0021471101036378854],[-3.8065758610607293e-7,-0.0006607110002110129,-0.0007506402795613657,-0.000613798169864559],[0.00017168654521724995,0.0007394513654453846,-0.0006509496204256683,0.002804955972250884],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":2,"scale":0.6,"place":[[0.9764030826277468,-0.12170593653098423,0.17839474557326362,0.3319503119772613],[0.15329465629071767,0.972455684445936,-0.1755867026329071,0.3097801159720621],[-0.15211104032168127,0.1987903589259355,0.9681655977209445,-0.8766814140130451],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed with the residue reach applied to closed records and no corner
/// repair (W3 X3 cells, PK-1298): two cones and a third; a closed
/// record's residue spans through its closure were dropped as dangling,
/// and the partition served a cone face holding two opposite sectors of
/// a crossing with both corners crossed (the lens between the records
/// an inner loop touching the outer at both ends, spliced at one): the
/// union declined as non-manifold at a point no two operands touch
/// (`clip_residue_reach`: a closed record has no end;
/// `BRep::repair_pinch_corners`).
#[test]
fn a_face_met_twice_at_a_crossing_keeps_its_corners_on_its_wedges() {
    passes(
        r#"{"cell":{"a":"C","b":"F","config":"X3"},"seed":1,"index":10104126,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.3187658860951784,-0.5822499567829283,-0.7479126270415778,-0.34624429970487075],[-0.40294705300510625,0.6309739121663124,-0.6629521812619966,-0.4189333280389198],[0.8579172351319538,0.5126957284704224,-0.03348294598339564,-1.6740709073461433],[0.0,0.0,0.0,1.0]],"scene":[[0.7900461385911839,0.46219954239912947,0.40273897489961785,-2.871992019240124],[-0.43184561364020674,-0.04669899777288035,0.9007377918055409,-0.34381368582696936],[0.4351281016860127,-0.8855454740514707,0.1627044821450324,0.2230353842012196],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":0,"scale":0.6,"place":[[0.9876153814308569,-0.05076952259353947,0.14845306981267614,-0.5744604088845566],[-0.0513863595373393,-0.9986787970201061,0.00032005620275382196,-0.21216929309874222],[0.14824068407384833,-0.007944555248577935,-0.9889194019874521,-0.6702452046635793],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed with the partition's vertex table (W4, generated corpus CT-X3
/// 7493): a cone and a torus with a third body, millimetres across; a
/// trim residue of one body pair crossed a record of another pair on a
/// face of their common body, the meeting search skipped residues, and
/// the N-ary union served half the fold's volume (6.2e-9 against
/// 1.28e-8). A residue meets the other pairs' records
/// (`meetings::record_meetings_over`).
#[test]
fn a_residue_crossing_another_pairs_record_is_a_vertex() {
    passes(
        r#"{"cell":{"a":"C","b":"T","config":"X3"},"seed":1,"index":10103118,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[0.656796504623116,0.6743880114419647,0.3373709553862187,-2.0574418119063824],[-0.3112480703571735,-0.16505880752020252,0.9358847304871177,-0.06497825871589646],[0.686835489920107,-0.7196918785726024,0.10149191939679428,-0.2706021168895215],[0.0,0.0,0.0,1.0]],"scene":[[0.0007229930935901192,-0.00011705144773246407,0.0006808670539868437,0.0026794870372009293],[0.0002899537168904941,0.0009459510847293091,-0.00014527004977224627,-0.0014941790978937628],[-0.0006270628586372952,0.00030244917570259293,0.0007178556034708134,0.001314251446384783],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.9631879073634053,0.1989856648825979,0.18075884564837885,-0.3816477415840205],[-0.24042979478847026,0.9384244777211005,0.24809879764290246,0.01960668188428018],[-0.12026042111550288,-0.2824255738864847,0.9517211914883538,-0.716437872870331],[0.0,0.0,0.0,1.0]]}}"#,
    );
}

/// Failed at b7de5049 for parts under about half a metre (generated
/// corpus PR-X3 1556, the 1 m tier scene at 1/4 and 1/128 size): a box
/// face's plane crossed a revolved face, continued past the box edge
/// across it and reached its rim once the plane's solver window did; the
/// span off the box face was emitted as a residue though it lies on the
/// plane's extension past the face, not in an opening of it, carving the
/// revolved face along a phantom, and the three-body union served 26
/// faces with a duplicated sheet, 1e-4..1e-3 off its pairwise fold
/// (`clip_residue_reach::off_span_in_opening`, PK-1456).
#[test]
fn a_residue_on_the_other_surfaces_extension_is_not_emitted() {
    let json = r#"{"cell":{"a":"P","b":"R","config":"X3"},"seed":1,"index":10103117,"variant_a":0,"variant_b":2,"b_scale":1.0,"place_b":[[0.9661216799743203,0.13136840064155964,0.2221513961164226,-1.9053433607031605],[-0.21941926859771615,0.8712760044506385,0.43901401872443013,0.47530101154818105],[-0.1358826112923957,-0.4728852581561511,0.870583395526787,0.3034493049209901],[0.0,0.0,0.0,1.0]],"scene":[[0.6090378533168255,0.37947989102877105,0.6964681654835524,0.8620007989796292],[-0.15788779594581476,-0.802532157256968,0.5753377968288281,2.44588951282549],[0.7772672237516552,-0.4603663203072844,-0.42885721867321425,-0.7267352958912703],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":{"variant":1,"scale":0.6,"place":[[0.9128468134606599,-0.3703876931398471,-0.1718244799941559,-0.9912053988022673],[-0.4060556006717443,-0.8676096669460975,-0.28700577517672105,0.40198203099435603],[-0.04277317287539674,0.3317625997490134,-0.9423927170187317,-0.5547437137019919],[0.0,0.0,0.0,1.0]]}}"#;
    let scene: super::generated_corpus::scene::Scene =
        serde_json::from_str(json).expect("a scene descriptor");
    for exponent in [-2, -7] {
        let scaled = scene.scaled_by_power_of_two(exponent);
        passes(&serde_json::to_string(&scaled).expect("a descriptor"));
    }
}
