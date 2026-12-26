//! The apex of a leaning cap beside its chord's end is merged into it.

use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::topology::BRep;

use super::super::{cap_surface, triangle_tilt};
use super::collapse_leaning_apexes;
use crate::mesh::{FaceMesh, MeshVertex};

/// Four facets round one vertex on a cylinder's side, over a rim chord a
/// fifth of a radian long: the vertex `apex` above the rim.
fn patch(brep: &BRep, apex: (f64, f64)) -> FaceMesh {
    let (face, surface) = brep
        .faces
        .iter()
        .find_map(|(f, x)| match x.surface.as_ref().map(|s| &s.geometry) {
            Some(s @ SurfaceGeometry::Cylinder { .. }) => Some((f, s)),
            _ => None,
        })
        .expect("a cylinder's side");
    let vertices = [(1.0, 0.0), (1.2, 0.0), apex, (1.1, 0.1), (0.9, 0.1)]
        .map(|uv| MeshVertex {
            position: surface.point_at(uv.0, uv.1),
            normal: surface.normal_at(uv.0, uv.1),
            uv,
        })
        .to_vec();
    FaceMesh {
        face,
        vertices,
        triangles: vec![[0, 1, 2], [1, 3, 2], [2, 3, 4], [0, 2, 4]],
    }
}

fn worst(brep: &BRep, mesh: &FaceMesh) -> f64 {
    let surface = cap_surface(brep, mesh.face).expect("surface");
    mesh.triangles
        .iter()
        .filter_map(|&t| triangle_tilt(mesh, &surface, t))
        .fold(0.0, f64::max)
}

#[test]
fn an_apex_beside_its_chords_end_is_merged_into_it() {
    let bound = 12.0_f64.to_radians();
    let brep = BRep::cylinder(1.0, 2.0).expect("cylinder");
    let mut meshes = [patch(&brep, (1.01, 0.001))];
    assert!(worst(&brep, &meshes[0]) > 2.0 * bound, "the cap leans");
    assert_eq!(
        collapse_leaning_apexes(&brep, &mut meshes, &[0], bound),
        vec![0]
    );
    assert_eq!(meshes[0].triangles, vec![[1, 3, 0], [0, 3, 4]]);
    assert!(worst(&brep, &meshes[0]) <= bound);
}

#[test]
fn a_cap_within_the_bound_keeps_its_apex() {
    let bound = 12.0_f64.to_radians();
    let brep = BRep::cylinder(1.0, 2.0).expect("cylinder");
    let mut meshes = [patch(&brep, (1.05, 0.05))];
    assert!(worst(&brep, &meshes[0]) <= bound);
    assert!(collapse_leaning_apexes(&brep, &mut meshes, &[0], bound).is_empty());
    assert_eq!(meshes[0].triangles.len(), 4);
}
