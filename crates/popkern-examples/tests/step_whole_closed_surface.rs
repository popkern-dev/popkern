//! A whole ball or ring torus written as one face bounded by a
//! `VERTEX_LOOP` (PK-1396) imports with the seams its chart needs: it
//! measures, cuts and goes back out to STEP. Before, the face had no loop and
//! every export of it declined "Loop not found" (jack_in_the_box.stp,
//! moon_buggy_asm.stp).

use std::f64::consts::PI;

use popkern_bool::{BoolOperation, boolean};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_io::step::document::StepDocument;
use popkern_io::step::export::{StepExportOptions, export_step};
use popkern_io::step::import::{StepImportOptions, import_step};
use popkern_measure::body_volume;

/// A STEP file of one face on `surface` (entity 10's keyword and sizes),
/// bounded by a vertex loop at `point`.
fn whole_face_file(surface: &str, sizes: &str, point: &str) -> String {
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',({point}));
#2=VERTEX_POINT('',#1);
#3=VERTEX_LOOP('',#2);
#4=FACE_BOUND('',#3,.T.);
#5=CARTESIAN_POINT('',(0.,0.,0.));
#6=DIRECTION('',(0.,0.,1.));
#7=DIRECTION('',(1.,0.,0.));
#8=AXIS2_PLACEMENT_3D('',#5,#6,#7);
#10={surface}('',#8,{sizes});
#11=ADVANCED_FACE('',(#4),#10,.T.);
#12=CLOSED_SHELL('',(#11));
#13=MANIFOLD_SOLID_BREP('',#12);
#14=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#15=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#16=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#17=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),#14,'','');
#18=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#17))GLOBAL_UNIT_ASSIGNED_CONTEXT((#14,#15,#16))REPRESENTATION_CONTEXT('',''));
#19=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#13),#18);
ENDSEC;
END-ISO-10303-21;
"
    )
}

fn import(data: &[u8]) -> (StepDocument, BRep) {
    let document = import_step(data, &StepImportOptions::default())
        .expect("import")
        .document;
    let body = document
        .products
        .iter()
        .flat_map(|p| p.shapes.iter())
        .flat_map(|s| s.solids.iter())
        .next()
        .expect("a body")
        .clone();
    (document, body)
}

fn serves(file: &str, seams: (usize, usize), volume: f64, cutter_radius: f64) {
    let tol = Tolerance::default();
    let near = |v: f64, want: f64| (v - want).abs() <= 1e-9 * want;
    let (document, body) = import(file.as_bytes());
    assert_eq!((body.vertices.len(), body.edges.len()), seams);
    assert!(body.validate_all().is_empty(), "{:?}", body.validate_all());
    assert!(near(body_volume(&body, &tol).expect("volume"), volume));

    let written = export_step(&document, &StepExportOptions::default()).expect("export");
    let (_, back) = import(&written);
    assert_eq!((back.vertices.len(), back.edges.len()), seams);
    assert!(near(body_volume(&back, &tol).expect("volume"), volume));

    let cutter = BRep::cylinder(cutter_radius, 10.0, tol).expect("cutter");
    let cut = |op| {
        let piece = boolean(op, body.clone(), cutter.clone(), tol, None).expect("boolean");
        body_volume(&piece, &tol).expect("volume")
    };
    let (inside, outside) = (
        cut(BoolOperation::Intersection),
        cut(BoolOperation::Subtraction),
    );
    assert!(inside > 0.0 && outside > 0.0);
    assert!((inside + outside - volume).abs() <= 1e-6 * volume);
}

#[test]
fn a_whole_ball_bounded_by_a_vertex_loop_is_a_body_like_any_other() {
    let file = whole_face_file("SPHERICAL_SURFACE", "2.", "0.,0.,2.");
    serves(&file, (2, 1), 4.0 / 3.0 * PI * 8.0, 1.0);
}

#[test]
fn a_whole_torus_bounded_by_a_vertex_loop_is_a_body_like_any_other() {
    let file = whole_face_file("TOROIDAL_SURFACE", "3.,1.", "4.,0.,0.");
    serves(&file, (1, 2), 2.0 * PI * PI * 3.0, 3.0);
}
