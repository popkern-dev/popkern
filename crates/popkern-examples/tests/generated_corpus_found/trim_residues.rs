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
