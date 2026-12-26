//! Round faces read from STEP files, cut in two (PK-1468, 1469, 1470).
//!
//! Halving every part of the CAx-IF corpus and measuring both halves found
//! three faults. Recorded failing states: a ball less a 3 degree wedge
//! measured as the wedge and could not be cut; a half torus whose section
//! was traced a turn away from its own trims was served uncut, a fifth of
//! the common missing; a wall bounded by two rims and no seam declined.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;
use popkern_io::{StepImportOptions, import_step};
use popkern_measure::body_volume;
use std::f64::consts::{PI, TAU};

/// The solid of a STEP file holding one body, its entities given.
fn read(entities: &str) -> BRep {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('part'),'2;1');\nFILE_NAME('part.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
{entities}\
#90=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));\n#91=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
#92=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#90,#91)) REPRESENTATION_CONTEXT('',''));\n\
#93=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#61),#92);\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    let read = import_step(text.as_bytes(), &StepImportOptions::default()).expect("import");
    let shapes = read.document.products.iter().flat_map(|p| &p.shapes);
    let solid = shapes
        .flat_map(|s| &s.solids)
        .next()
        .expect("solid")
        .clone();
    let found = solid.validate_all();
    assert!(found.is_empty(), "{found:?}");
    solid
}

/// A ball of radius `r` about the origin less the wedge between longitudes
/// `from` and `from + wedge`: the ball's face and two half discs.
fn ball_less_wedge(r: f64, from: f64, wedge: f64) -> BRep {
    let to = from + wedge;
    // A half disc's plane faces out of the body, into the wedge.
    let into = |a: f64, s: f64| format!("({:.17e},{:.17e},0.)", -s * a.sin(), s * a.cos());
    let along = |a: f64| format!("({:.17e},{:.17e},0.)", a.cos(), a.sin());
    // About this axis a half circle runs from the south pole by its longitude.
    let turn = |a: f64| format!("({:.17e},{:.17e},0.)", a.sin(), -a.cos());
    read(&format!(
        "#5=SPHERICAL_SURFACE('',#4,{r:.17e});\n\
#6=CARTESIAN_POINT('',(0.,0.,{:.17e}));\n#7=VERTEX_POINT('',#6);\n#8=CARTESIAN_POINT('',(0.,0.,{r:.17e}));\n#9=VERTEX_POINT('',#8);\n#10=DIRECTION('',(0.,0.,-1.));\n\
#11=DIRECTION('',{});\n#12=AXIS2_PLACEMENT_3D('',#1,#11,#10);\n#13=CIRCLE('',#12,{r:.17e});\n#14=EDGE_CURVE('',#7,#9,#13,.T.);\n\
#15=DIRECTION('',{});\n#16=AXIS2_PLACEMENT_3D('',#1,#15,#10);\n#17=CIRCLE('',#16,{r:.17e});\n#18=EDGE_CURVE('',#7,#9,#17,.T.);\n\
#19=VECTOR('',#2,1.);\n#20=LINE('',#6,#19);\n#21=EDGE_CURVE('',#7,#9,#20,.T.);\n\
#30=ORIENTED_EDGE('',*,*,#18,.F.);\n#31=ORIENTED_EDGE('',*,*,#14,.T.);\n#32=EDGE_LOOP('',(#30,#31));\n#33=FACE_OUTER_BOUND('',#32,.T.);\n#34=ADVANCED_FACE('',(#33),#5,.T.);\n\
#38=DIRECTION('',{});\n#40=DIRECTION('',{});\n#41=AXIS2_PLACEMENT_3D('',#1,#40,#38);\n#42=PLANE('',#41);\n#43=ORIENTED_EDGE('',*,*,#14,.F.);\n#44=ORIENTED_EDGE('',*,*,#21,.T.);\n#45=EDGE_LOOP('',(#43,#44));\n#46=FACE_OUTER_BOUND('',#45,.T.);\n#47=ADVANCED_FACE('',(#46),#42,.T.);\n\
#49=DIRECTION('',{});\n#50=DIRECTION('',{});\n#51=AXIS2_PLACEMENT_3D('',#1,#49,#50);\n#52=PLANE('',#51);\n#53=ORIENTED_EDGE('',*,*,#18,.T.);\n#54=ORIENTED_EDGE('',*,*,#21,.F.);\n#55=EDGE_LOOP('',(#53,#54));\n#56=FACE_OUTER_BOUND('',#55,.T.);\n#57=ADVANCED_FACE('',(#56),#52,.T.);\n\
#60=CLOSED_SHELL('',(#34,#47,#57));\n#61=MANIFOLD_SOLID_BREP('',#60);\n",
        -r,
        turn(from),
        turn(to),
        along(from),
        into(from, 1.0),
        into(to, -1.0),
        along(to),
    ))
}

/// Both halves of `body` against the half space above `z = 0` turned by
/// `turn`: each valid, and together the whole.
fn assert_halved(case: &str, body: &BRep, turn: &Transform3) -> [f64; 2] {
    let tool = BRep::unit_cube()
        .and_then(|b| b.transform(&Transform3::translation(-0.5, -0.5, 0.0)))
        .and_then(|b| b.transform(&Transform3::scale_uniform(20.0)))
        .and_then(|b| b.transform(turn))
        .expect("tool");
    let ops = [BoolOperation::Intersection, BoolOperation::Subtraction];
    let halves = ops.map(|op| {
        let half = boolean(op, body.clone(), tool.clone());
        let half = half.unwrap_or_else(|e| panic!("{case} {op:?}: {e}"));
        let found = half.validate_all();
        assert!(found.is_empty(), "{case} {op:?}: {found:?}");
        body_volume(&half).expect("volume")
    });
    let whole = body_volume(body).expect("volume");
    let sum = halves[0] + halves[1];
    assert!(
        (sum - whole).abs() < 1e-7 * whole,
        "{case}: {sum} of {whole}"
    );
    halves
}

#[test]
fn a_ball_less_a_thin_wedge_is_the_rest_of_the_ball() {
    let r = 1.5;
    for (from, degrees) in [
        (0.0, 3.0_f64),
        (-3.0, 3.0),
        (100.0, 3.0),
        (-40.0, 40.0),
        (20.0, 120.0),
        (200.0, 300.0),
    ] {
        let case = format!("wedge of {degrees} from {from}");
        let ball = ball_less_wedge(r, f64::to_radians(from), degrees.to_radians());
        let want = 4.0 / 3.0 * PI * r.powi(3) * (1.0 - degrees.to_radians() / TAU);
        let got = body_volume(&ball).expect("volume");
        assert!((got - want).abs() < 1e-9 * want, "{case}: {got} {want}");
        let level = assert_halved(&case, &ball, &Transform3::rotation_x(0.0));
        assert!(
            (level[0] - 0.5 * want).abs() < 1e-7 * want,
            "{case}: {level:?}"
        );
        assert_halved(&case, &ball, &Transform3::rotation_x(0.7));
    }
}

/// Half a ring about z, y > 0: its face bounded by the two circles round the
/// tube, their vertices `at` round it, and no seam between them; two discs.
fn half_ring(big: f64, small: f64, at: f64) -> BRep {
    let (c, s) = (small * at.cos(), small * at.sin());
    let circle = |x: f64| {
        // The tube at longitude 0 (x > 0) or a half turn on (x < 0).
        format!("({x:.17e},0.,0.)")
    };
    read(&format!(
        "#5=TOROIDAL_SURFACE('',#4,{big:.17e},{small:.17e});\n\
#6=DIRECTION('',(0.,-1.,0.));\n#7=DIRECTION('',(-1.,0.,0.));\n#8=DIRECTION('',(0.,1.,0.));\n\
#10=CARTESIAN_POINT('',{});\n#11=AXIS2_PLACEMENT_3D('',#10,#6,#3);\n#12=CIRCLE('',#11,{small:.17e});\n#13=CARTESIAN_POINT('',({:.17e},0.,{s:.17e}));\n#14=VERTEX_POINT('',#13);\n#15=EDGE_CURVE('',#14,#14,#12,.T.);\n\
#20=CARTESIAN_POINT('',{});\n#21=AXIS2_PLACEMENT_3D('',#20,#8,#7);\n#22=CIRCLE('',#21,{small:.17e});\n#23=CARTESIAN_POINT('',({:.17e},0.,{s:.17e}));\n#24=VERTEX_POINT('',#23);\n#25=EDGE_CURVE('',#24,#24,#22,.T.);\n\
#30=ORIENTED_EDGE('',*,*,#15,.F.);\n#31=EDGE_LOOP('',(#30));\n#32=FACE_BOUND('',#31,.T.);\n#33=ORIENTED_EDGE('',*,*,#25,.T.);\n#34=EDGE_LOOP('',(#33));\n#35=FACE_BOUND('',#34,.T.);\n#36=ADVANCED_FACE('',(#32,#35),#5,.T.);\n\
#40=PLANE('',#11);\n#41=ORIENTED_EDGE('',*,*,#15,.T.);\n#42=EDGE_LOOP('',(#41));\n#43=FACE_OUTER_BOUND('',#42,.T.);\n#44=ADVANCED_FACE('',(#43),#40,.T.);\n\
#50=AXIS2_PLACEMENT_3D('',#20,#6,#7);\n#51=PLANE('',#50);\n#52=ORIENTED_EDGE('',*,*,#25,.F.);\n#53=EDGE_LOOP('',(#52));\n#54=FACE_OUTER_BOUND('',#53,.T.);\n#55=ADVANCED_FACE('',(#54),#51,.T.);\n\
#60=CLOSED_SHELL('',(#36,#44,#55));\n#61=MANIFOLD_SOLID_BREP('',#60);\n",
        circle(big),
        big + c,
        circle(-big),
        -(big + c),
    ))
}

/// Cut across the tube at any angle round the ring, its section is traced on
/// any turn of the tube.
#[test]
fn a_half_ring_is_cut_whatever_turn_its_section_is_traced_on() {
    let (big, small) = (2.0, 0.5);
    let half = PI * PI * big * small * small;
    for at in [0.0, 1.3, 2.9, PI, 4.4, 5.9] {
        let ring = half_ring(big, small, at);
        let got = body_volume(&ring).expect("volume");
        assert!((got - half).abs() < 1e-9 * half, "{at}: {got} {half}");
        for tilt in [0.4, 1.4, 2.6] {
            let case = format!("vertices {at} round the tube, cut at {tilt}");
            // The half space above z = 0 stood on edge, then turned.
            let across = Transform3::rotation_z(tilt).compose(&Transform3::rotation_x(-0.5 * PI));
            let parts = assert_halved(&case, &ring, &across);
            let left = half * (1.0 - tilt / PI);
            assert!(
                (parts[0] - left).abs() < 1e-7 * half,
                "{case}: {parts:?} {left}"
            );
            let oblique = Transform3::rotation_y(0.5).compose(&across);
            assert_halved(&case, &ring, &oblique);
        }
    }
}
