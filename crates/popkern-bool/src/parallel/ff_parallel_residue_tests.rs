//! A trim residue's end shared with a kept sibling follows the
//! sibling's junction refinement; its free end and an end the
//! refinement left alone stay.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;

use super::follow_sibling_ends;

fn line(a: Point3, b: Point3) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![a, b],
        weights: vec![1.0, 1.0],
    }
}

fn plane(normal: Vec3, v_axis: Vec3) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis,
    }
}

/// A residue along the x axis, on the planes z = 0 and y = 0 (u = x on
/// both), from the origin to (1, 0, 0).
fn residue(shared: (bool, bool)) -> crate::clip::TrimResidue {
    let piece = CurveOnSurface {
        curve_3d: line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        curve_uv1: line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        curve_uv2: line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
        is_closed: false,
        account: popkern_core::geometry::curve_account::CurveAccount::given(false),
    };
    (true, piece, shared)
}

fn ends(r: &crate::clip::TrimResidue) -> (Point3, Point3, Point3) {
    let c = &r.1;
    let (t0, t1) = c.curve_3d.parameter_range();
    (
        c.curve_3d.point_at(t0),
        c.curve_3d.point_at(t1),
        c.curve_uv1.point_at(t0),
    )
}

#[test]
fn a_shared_residue_end_follows_its_refined_sibling() {
    let tol = Tolerance::default();
    let surfaces = (
        plane(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.0)),
        plane(Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
    );
    // The kept sibling's end at the origin was refined 2.85e-5 along
    // the source onto its junction; another kept end, at (1, 0, 0),
    // stayed.
    let junction = Point3::new(-2.85e-5, 0.0, 0.0);
    let moved = [
        (Point3::new(0.0, 0.0, 0.0), junction),
        (Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)),
    ];
    let mut residues = vec![residue((true, true)), residue((false, true))];
    follow_sibling_ends(&mut residues, &moved, (&surfaces.0, &surfaces.1), &tol);

    let (start, end, uv_start) = ends(&residues[0]);
    assert!(
        start.distance_to(&junction) < 1e-12,
        "the shared end meets the sibling's refined end: {start:?}"
    );
    assert!(
        (uv_start.x - junction.x).abs() < 1e-12,
        "its chart follows: {uv_start:?}"
    );
    assert!(
        end.distance_to(&Point3::new(1.0, 0.0, 0.0)) < 1e-12,
        "an end the refinement left alone stays: {end:?}"
    );
    let (start, _, _) = ends(&residues[1]);
    assert!(
        start.distance_to(&Point3::new(0.0, 0.0, 0.0)) < 1e-12,
        "a free end (a slit tip) never moves: {start:?}"
    );
}
