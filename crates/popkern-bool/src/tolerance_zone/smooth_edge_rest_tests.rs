use super::runs_through;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, EdgeHandle};

/// The plane through `at` square to `normal`.
fn plane(at: Point3, normal: Vec3) -> SurfaceGeometry {
    let normal = normal.normalized().expect("a direction");
    let (u_axis, v_axis) = popkern_core::geometry::analytic_surfaces::orthonormal_basis(normal);
    SurfaceGeometry::Plane {
        origin: at,
        normal,
        u_axis,
        v_axis,
    }
}

/// The middle of the first edge `wanted` picks: its handle, parameter,
/// point, direction and outward normals of its two faces.
fn middle(
    brep: &BRep,
    wanted: impl Fn(bool) -> bool,
) -> (EdgeHandle, f64, Point3, Vec3, [Vec3; 2]) {
    use popkern_core::geometry::surface::SurfaceEval as _;
    for (h, e) in brep.edges.iter() {
        let (f1, f2) = crate::intersect_edge_face::faces_of_edge(brep, h).expect("faces");
        if !wanted(f1 == f2) {
            continue;
        }
        let c = e.curve.as_ref().expect("curve");
        let t = 0.5 * (c.t_start + c.t_end);
        let p = c.geometry.point_at(t);
        let normal = |f| {
            let s = brep
                .faces
                .get(f)
                .and_then(|f| f.surface.as_ref())
                .expect("surface");
            let (u, v) = s.geometry.closest_point(&p).expect("foot");
            let n = s.geometry.normal_at(u, v);
            if s.orientation { n } else { -n }
        };
        let along = c.geometry.tangent_at(t).normalized().expect("direction");
        return (h, t, p, along, [normal(f1), normal(f2)]);
    }
    panic!("no such edge");
}

/// A shallow plane holding a rod's seam runs through the rod's wall; the
/// plane the wall is tangent to does not.
#[test]
fn a_seam_runs_through_a_face_it_lies_across() {
    let rod = BRep::cylinder(1.0, 4.0).expect("rod");
    let (seam, t, p, along, [out, _]) = middle(&rod, |same| same);
    let across = out.cross(&along);
    let through = |tilt: f64| {
        let face = plane(p, out + across * tilt);
        runs_through(&rod, (seam, t), (&face, (0.0, 0.0)), 1.0e-8)
    };
    assert!(through(0.01), "a face at a hundredth crosses the wall");
    assert!(!through(0.0), "the tangent face touches it");
}

/// A block's edge resting on a face is a ridge: the face touches the block.
#[test]
fn a_ridge_resting_on_a_face_does_not_run_through_it() {
    let square =
        [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let block = BRep::prism(&square, Vec3::new(0.0, 0.0, 1.0), 1.0).expect("block");
    let (ridge, t, p, _, [n1, n2]) = middle(&block, |same| !same);
    let face = plane(p, n1 + n2);
    assert!(!runs_through(
        &block,
        (ridge, t),
        (&face, (0.0, 0.0)),
        1.0e-8
    ));
}
