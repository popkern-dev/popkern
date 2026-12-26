use super::*;
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_mesh::MeshVertex;

/// PK-1138: the mesher closes a curved rim with triangles whose three
/// vertices lie on one chart row: collinear in (u, v), they cover no
/// surface, while their facets span the arc's sagitta off it. Taken
/// flat, two spherical sectors' common read 1.6e-3 low with its area
/// exact. A cone's rim chord closed by such a triangle leaves the
/// face's volume and area terms as they were.
#[test]
fn a_triangle_collinear_in_uv_adds_only_its_slivers() {
    let tol = Tolerance::default();
    let brep = BRep::cone(4.0, 4.0)
        .and_then(|c| c.transform(&Transform3::translation(1.0, 2.0, 3.0)))
        .expect("cone");
    let mesh = crate::body::tessellate_fine(&brep).expect("mesh");
    let (fm, surface) = mesh
        .face_meshes
        .iter()
        .find_map(|fm| {
            let s = &brep.faces[fm.face].surface.as_ref()?.geometry;
            matches!(s, SurfaceGeometry::Cone { .. }).then_some((fm, s))
        })
        .expect("cone face mesh");
    let gate = 100.0 * tol.linear();
    // Three points of the rim row, its arc's sagitta between them.
    let rim = fm
        .vertices
        .iter()
        .map(|v| v.uv.1)
        .fold(f64::NEG_INFINITY, f64::max);
    let mut closed = fm.clone();
    let first = closed.vertices.len();
    for u in [1.0, 1.05, 1.1] {
        closed.vertices.push(MeshVertex {
            position: surface.point_at(u, rim),
            uv: (u, rim),
            ..fm.vertices[0].clone()
        });
    }
    closed.triangles.push([first, first + 1, first + 2]);
    for kind in [Integrand::Volume, Integrand::Area] {
        let before = face_quadrature(&brep, fm, Some(surface), gate, kind);
        let after = face_quadrature(&brep, &closed, Some(surface), gate, kind);
        assert!(
            (after - before).abs() < 1e-12 * before.abs().max(1.0),
            "{kind:?}: {before} -> {after}"
        );
    }
}

/// Sphere, cylinder and cone primitives far from the origin, their
/// meshes reading their faces, measure their closed forms to 1e-10
/// relative (PK-1186: the exact term stands in only for a misread face).
#[test]
fn analytic_faces_far_from_the_origin_read_their_exact_volume() {
    let pi = std::f64::consts::PI;
    let place = |b: BRep| {
        b.transform(&Transform3::rotation_x(0.7))
            .and_then(|b| b.transform(&Transform3::translation(100.0, -60.0, 35.0)))
            .expect("placed")
    };
    let cases = [
        (BRep::sphere(3.0).expect("ball"), 4.0 / 3.0 * pi * 27.0),
        (BRep::cylinder(1.5, 4.0).expect("rod"), pi * 2.25 * 4.0),
        (BRep::cone(2.0, 5.0).expect("cone"), pi * 4.0 * 5.0 / 3.0),
    ];
    for (body, want) in cases {
        let v = crate::body_volume(&place(body)).expect("volume");
        assert!((v - want).abs() < 1e-10 * want, "volume {v} for {want}");
    }
}

/// A measuring mesh that covers part of a sphere face twice (as the
/// fallback grid did beside a pole) moves the mesh's quadrature, and the
/// face takes its exact term, which reads only the mesh's orientation
/// (PK-1186).
#[test]
fn a_double_covering_mesh_leaves_the_exact_term() {
    let body = BRep::sphere(3.0)
        .and_then(|b| b.transform(&Transform3::translation(5.0, 5.0, 13.0)))
        .expect("ball");
    let mut mesh = crate::body::tessellate_fine(&body).expect("mesh");
    let fm = &mut mesh.face_meshes[0];
    let extra: Vec<[usize; 3]> = fm
        .triangles
        .iter()
        .take(fm.triangles.len() / 10)
        .copied()
        .collect();
    fm.triangles.extend(extra);
    let fm = &mesh.face_meshes[0];
    let sof = body
        .faces
        .get(fm.face)
        .and_then(|f| f.surface.as_ref())
        .expect("surface");
    let exact = analytic::exact_face_term(&body, fm, sof).expect("exact term");
    let quad = face_quadrature(&body, fm, Some(&sof.geometry), 1e-4, Integrand::Volume);
    let want = 4.0 / 3.0 * std::f64::consts::PI * 27.0;
    assert!(
        (exact.abs() - want).abs() < 1e-10 * want,
        "exact {exact} for {want}"
    );
    assert!(
        (quad.abs() - want).abs() > 1e-3 * want,
        "quadrature {quad} unmoved"
    );
}

/// A free-form wall meshed by few facets stands under its surface by more
/// than the region's allowance, and keeps its exact term; a mesh of part of
/// the wall does not vouch for the whole of it.
#[test]
fn a_coarse_mesh_leaves_a_free_form_wall_its_exact_term() {
    use popkern_core::geometry::NurbsCurve;
    // The solid r² ≤ z ≤ 1: the wall's term, about the origin, is a third
    // of r = 1 at z = 1 less the disc's: V − ⅓·π.
    let points = [
        (0.0, 0.0),
        (0.5, 0.0),
        (1.0, 1.0),
        (0.5, 1.0),
        (0.0, 1.0),
        (0.0, 0.5),
        (0.0, 0.0),
    ];
    let profile = popkern_sweep::SweepProfile::Wire(NurbsCurve {
        control_points: points.map(|(r, z)| Point3::new(r, 0.0, z)).to_vec(),
        weights: vec![1.0; 7],
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
        degree: 2,
    });
    let turn = 2.0 * std::f64::consts::PI;
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let body = popkern_sweep::revolve(&profile, &Point3::new(0.0, 0.0, 0.0), &axis, turn, None)
        .expect("paraboloid")
        .brep;
    let coarse = popkern_mesh::TessellationOptions {
        chord_height: 0.2,
        max_subdivisions: 4,
        max_facet_angle: 1.5,
        min_subdivisions: 1,
    };
    let mesh = popkern_mesh::tessellate(&body, &coarse).expect("mesh");
    let (mut fell_short, mut short) = (false, Vec::new());
    for fm in &mesh.face_meshes {
        let surface = &body.faces[fm.face]
            .surface
            .as_ref()
            .expect("surface")
            .geometry;
        let Some(exact) = crate::face_green::trim_integrals(&body, fm.face, Integrand::Volume)
        else {
            continue;
        };
        let facets = facet_magnitude(fm, Integrand::Area);
        short.push((exact.area, facets));
        fell_short |= (exact.area - facets).abs() > REGION_AGREEMENT * facets;
        let term = trimmed_term(&body, fm, surface, 1e-6).expect("the exact term stands");
        assert!(
            (term.abs() - exact.divergence.abs()).abs() < 1e-12,
            "{term}"
        );
        let mut part = fm.clone();
        part.triangles.truncate(fm.triangles.len() / 2);
        assert_eq!(trimmed_term(&body, &part, surface, 1e-6), None);
    }
    assert!(
        fell_short,
        "the mesh is not coarse enough to ask: {short:?}"
    );
}
