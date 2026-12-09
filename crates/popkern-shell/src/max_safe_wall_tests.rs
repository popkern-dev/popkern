use super::*;
use popkern_core::tolerance::Tolerance;

/// A cube's corner moves along the diagonal at unit speed per face:
/// three faces' least squares give (−1, −1, −1) inward from the corner
/// at the origin, two faces at an edge (−1, −1, 0), one face its normal.
#[test]
fn a_boundary_sample_moves_with_the_edge_or_corner_of_its_faces() {
    let tol = Tolerance::default();
    let brep = BRep::unit_cube(tol).expect("cube");
    let motions: HashMap<FaceHandle, f64> = brep.faces.keys().map(|f| (f, -1.0)).collect();
    let walls = wall_faces(&brep, &motions);
    let normal = |p: &Point3, w: &WallFace| {
        w.entry
            .nearest(p)
            .and_then(|n| w.entry.surface_normal(n.uv))
            .expect("a normal")
    };
    let check = |p: Point3, want: Vec3| {
        let (fi, w) = walls
            .iter()
            .enumerate()
            .find(|(_, w)| w.entry.nearest(&p).is_some_and(|n| n.distance < 1e-9))
            .expect("a face holding p");
        let neighbours: Vec<usize> = (0..walls.len())
            .filter(|&k| k != fi && !walls[k].verts.is_disjoint(&walls[fi].verts))
            .collect();
        let (v, _, _) = edge_velocity(&walls, &neighbours, fi, &p, normal(&p, w), tol.linear());
        assert!((v - want).length() < 1e-9, "{p:?}: {v:?} vs {want:?}");
    };
    check(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0));
    check(Point3::new(0.5, 0.0, 0.0), Vec3::new(0.0, 1.0, 1.0));
    check(Point3::new(0.5, 0.5, 0.0), Vec3::new(0.0, 0.0, 1.0));
}
