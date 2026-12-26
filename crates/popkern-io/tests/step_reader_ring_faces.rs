//! PK-1468: a round face bounded by rings alone gets its seam at import,
//! wherever the rims' vertices stand, and cuts as the kernel's own does.
//!
//! Recorded failing state: 161 of 196 halvings of imported parts with such
//! a face were declined ("cut only one of the two faces", undecided rays).

use popkern_io::{StepImportOptions, import_step};
use std::f64::consts::{PI, TAU};

/// A wall between z = 0 (radius `r0`) and z = `h` (`r1`), its rims' vertices
/// at angles `a0` and `a1`, no edge between them: a cylinder or a cone.
fn wall_step((r0, r1): (f64, f64), h: f64, (a0, a1): (f64, f64)) -> String {
    let at =
        |r: f64, a: f64, z: f64| format!("({:.17e},{:.17e},{z:.17e})", r * a.cos(), r * a.sin());
    let surface = if r0 == r1 {
        format!("CYLINDRICAL_SURFACE('',#4,{r0:.17e})")
    } else {
        format!(
            "CONICAL_SURFACE('',#4,{r0:.17e},{:.17e})",
            ((r1 - r0) / h).atan()
        )
    };
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('wall'),'2;1');\nFILE_NAME('wall.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
#5=CIRCLE('',#4,{r0:.17e});\n#6=CARTESIAN_POINT('',(0.,0.,{h:.17e}));\n#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);\n#8=CIRCLE('',#7,{r1:.17e});\n\
#10={surface};\n\
#11=CARTESIAN_POINT('',{p0});\n#12=VERTEX_POINT('',#11);\n#13=EDGE_CURVE('',#12,#12,#5,.T.);\n\
#14=CARTESIAN_POINT('',{p1});\n#15=VERTEX_POINT('',#14);\n#16=EDGE_CURVE('',#15,#15,#8,.T.);\n\
#20=ORIENTED_EDGE('',*,*,#13,.T.);\n#21=EDGE_LOOP('',(#20));\n#22=FACE_BOUND('',#21,.T.);\n\
#23=ORIENTED_EDGE('',*,*,#16,.F.);\n#24=EDGE_LOOP('',(#23));\n#25=FACE_BOUND('',#24,.T.);\n\
#26=ADVANCED_FACE('',(#22,#25),#10,.T.);\n\
#30=DIRECTION('',(0.,0.,-1.));\n#31=AXIS2_PLACEMENT_3D('',#1,#30,#3);\n#32=PLANE('',#31);\n#33=ORIENTED_EDGE('',*,*,#13,.F.);\n#34=EDGE_LOOP('',(#33));\n#35=FACE_OUTER_BOUND('',#34,.T.);\n#36=ADVANCED_FACE('',(#35),#32,.T.);\n\
#40=PLANE('',#7);\n#41=ORIENTED_EDGE('',*,*,#16,.T.);\n#42=EDGE_LOOP('',(#41));\n#43=FACE_OUTER_BOUND('',#42,.T.);\n#44=ADVANCED_FACE('',(#43),#40,.T.);\n\
#50=CLOSED_SHELL('',(#26,#36,#44));\n#51=MANIFOLD_SOLID_BREP('',#50);\n\
#52=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.));\n#53=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
#54=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#52,#53)) REPRESENTATION_CONTEXT('',''));\n\
#55=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#51),#54);\nENDSEC;\nEND-ISO-10303-21;\n",
        p0 = at(r0, a0, 0.0),
        p1 = at(r1, a1, h),
    )
}

#[test]
fn a_wall_between_two_rims_gets_its_seam_wherever_their_vertices_stand() {
    let h = 4.0;
    for (r0, r1) in [(1.5, 1.5), (1.0, 2.0)] {
        for (a0, a1) in [
            (0.0, 0.0),
            (0.0, 0.5 * PI),
            (PI, 0.3),
            (2.0, 6.0),
            (0.25 * TAU, PI),
        ] {
            let case = format!("radii {r0} {r1}, vertices at {a0} {a1}");
            let text = wall_step((r0, r1), h, (a0, a1));
            let read = import_step(text.as_bytes(), &StepImportOptions::default()).expect("import");
            let shapes = read.document.products.iter().flat_map(|p| &p.shapes);
            let wall = shapes.flat_map(|s| &s.solids).next().expect("solid");
            assert!(!wall.faces.keys().any(|f| wall.is_ring_face(f)), "{case}");
            let found = wall.validate_all();
            assert!(found.is_empty(), "{case}: {found:?}");
            for edge in wall.edges.keys() {
                let strays = wall.measure_edge_deviation(edge);
                assert!(strays < 1e-9, "{case}: {edge:?} strays {strays}");
            }
            let want = PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
            let mesh =
                popkern_mesh::tessellate(wall, &popkern_mesh::TessellationOptions::default())
                    .expect("mesh");
            let six: f64 = mesh
                .triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.map(|i| mesh.vertices[i].position);
                    a.x * (b.y * c.z - b.z * c.y)
                        + a.y * (b.z * c.x - b.x * c.z)
                        + a.z * (b.x * c.y - b.y * c.x)
                })
                .sum();
            let got = six / 6.0;
            assert!((got - want).abs() < 1e-2 * want, "{case}: {got} {want}");
        }
    }
}
