//! Orientation votes see each face's boundary in one fixed order.

use popkern_core::topology::BRep;

use crate::TessellationOptions;

/// Two extractions of the same face boundary list the same segments in
/// the same order. Each counting map gets its own random hash seed, so
/// without the sort two calls disagree (PK-796).
#[test]
fn boundary_segments_come_out_in_one_order() {
    let brep = BRep::cylinder(1.0, 2.0).unwrap();
    let mesh = crate::tessellate(&brep, &TessellationOptions::default()).unwrap();
    let face = mesh.face_map[0];
    let faces = crate::face_pass::tessellate_face_pass(
        &brep,
        &[face],
        Default::default(),
        &crate::boundary_first::sample_edges(&brep, &TessellationOptions::default(), None),
        (
            &TessellationOptions::default(),
            crate::AtlasRung::Structured,
        ),
        false,
        None,
    );
    let fm = match faces.into_iter().next().unwrap() {
        crate::face_pass::FacePassOutcome::BoundaryFirst(fm) => fm,
        crate::face_pass::FacePassOutcome::UniformGrid { mesh, .. } => mesh.unwrap(),
    };
    let first = super::boundary_segments(&fm);
    assert!(first.len() > 16, "a boundary with {} segments", first.len());
    for _ in 0..8 {
        assert_eq!(super::boundary_segments(&fm), first);
    }
}

/// A cavity meshes facing its void however coarse the facets: here it
/// stands 2e-8 m from a round wall, so coarse facets cut inside it.
/// Recorded failing state: a ray cast at the wall's facets
/// read the cavity as outside at some chord heights, and the mesh's
/// volume was the solid's plus the cavity's.
#[test]
fn a_cavity_beside_the_wall_faces_its_void_at_every_chord() {
    use popkern_core::geometry::Transform3;
    let rod = BRep::cylinder(1.0, 2.0).unwrap();
    let side: f64 = 0.02;
    let cube = BRep::unit_cube()
        .unwrap()
        .transform(&Transform3::scale_uniform(side))
        .unwrap();
    // The cube's far corners stand just inside the wall.
    let reach = (1.0 - side * side / 4.0).sqrt() - 2e-8 - side;
    for turn in [0.1, 0.4, 0.7, 1.0, 1.3] {
        let hole = cube
            .transform(&Transform3::translation(reach, -side / 2.0, 1.0))
            .and_then(|b| b.transform(&Transform3::rotation_z(turn)))
            .unwrap();
        let hollow = popkern_bool::boolean(
            popkern_bool::BoolOperation::Subtraction,
            rod.clone(),
            hole.clone(),
        )
        .unwrap();
        assert_eq!(hollow.cavity_regions().len(), 1, "a cavity");
        for chord_height in [0.05, 0.02, 0.01, 0.005, 0.002] {
            let options = TessellationOptions {
                chord_height,
                ..Default::default()
            };
            let volume = |b: &BRep| {
                let mesh = crate::tessellate(b, &options).unwrap();
                let six: f64 = mesh
                    .triangles
                    .iter()
                    .map(|t| {
                        let [a, b, c] = t.map(|i| mesh.vertices[i].position);
                        a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                            + a.z * (b.x * c.y - b.y * c.x)
                    })
                    .sum();
                six / 6.0
            };
            let (whole, bite) = (volume(&rod), volume(&hole));
            let got = volume(&hollow);
            assert!(
                (got - (whole - bite)).abs() < 0.5 * bite,
                "turn {turn} chord {chord_height}: {got}, rod {whole} less hole {bite}"
            );
        }
    }
}
