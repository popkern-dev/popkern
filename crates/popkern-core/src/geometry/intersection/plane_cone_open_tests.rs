use super::super::super::pair_oracle::{Draw, furthest_from_curves, shared_points};
use super::super::super::surface_surface::intersect_surfaces;
use super::*;
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::SurfaceEval;
use std::f64::consts::TAU;

type Window = ((f64, f64), (f64, f64));
const ACROSS: Window = ((-9.0, 9.0), (-9.0, 9.0));

fn plane(origin: Point3, normal: Vec3) -> SurfaceGeometry {
    let (u_axis, v_axis) = orthonormal_basis(normal);
    SurfaceGeometry::Plane {
        origin,
        normal,
        u_axis,
        v_axis,
    }
}

/// Each cut is one conic whose pcurves run with it, and holds every point
/// the two surfaces share.
fn cut_exactly(plane: &SurfaceGeometry, cone: &SurfaceGeometry, rows: (f64, f64), arcs: usize) {
    let tol = Tolerance::default();
    let window = ((0.0, TAU), rows);
    let found = intersect_surfaces(plane, ACROSS.0, ACROSS.1, cone, window.0, window.1, &tol)
        .expect("cut")
        .intersections;
    assert_eq!(found.len(), arcs);
    for i in &found {
        let SurfaceSurfaceIntersection::Curve(c) = i else {
            panic!("a curve");
        };
        assert_eq!(c.account.method, CurveMethod::Conic);
        // An arc runs out of the rows asked for; it does not end in a touch.
        assert!(
            arcs > 1 || c.account.ends == EDGE_TO_EDGE,
            "{:?}",
            c.account
        );
        let (t0, t1) = c.curve_3d.parameter_range();
        for k in 0..=400 {
            let t = t0 + (t1 - t0) * f64::from(k) / 400.0;
            let p = c.curve_3d.point_at(t);
            for (s, uv) in [(plane, &c.curve_uv1), (cone, &c.curve_uv2)] {
                let q = uv.point_at(t);
                let on_rows = s.kind() == crate::geometry::surface_kind::SurfaceKind::Plane
                    || (q.y > rows.0 && q.y < rows.1);
                let off = s.point_at(q.x, q.y).distance_to(&p);
                assert!(!on_rows || off < 1e-9, "{off:e} off at {k}");
            }
        }
    }
    let points = shared_points((cone, window), (plane, ACROSS), 40);
    assert!(!points.is_empty());
    let off = furthest_from_curves(&points, &found);
    assert!(off < 1e-9, "{off:e} off");
}

/// Recorded failing state: every plane leaning past a ruling was marched,
/// in silence.
#[test]
fn a_plane_past_a_ruling_cuts_a_hyperbola() {
    let mut draw = Draw::new(5);
    for _ in 0..60 {
        let half_angle = draw.between(0.1, 1.2);
        let axis = draw.direction();
        let cone = SurfaceGeometry::Cone {
            apex: draw.point(1.0),
            axis,
            half_angle,
        };
        let SurfaceGeometry::Cone { apex, .. } = cone else {
            unreachable!()
        };
        // From along the axis to nearly along a ruling.
        let across = orthonormal_basis(axis).0;
        let lean = draw.between(0.0, 0.98) * half_angle.sin();
        let normal = across * (1.0 - lean * lean).sqrt() + axis * lean;
        let origin = apex + normal * draw.between(0.01, 0.3);
        cut_exactly(&plane(origin, normal), &cone, (0.05, 2.5), 1);
    }
}

/// A plane along a ruling, and the ones beside it on both sides, are one
/// arc: nothing happens where a hyperbola turns into a parabola.
#[test]
fn a_plane_along_a_ruling_cuts_a_parabola() {
    let half_angle = 0.6_f64;
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle,
    };
    for turn in [0.0, 1e-16, 1e-13, -1e-12, -1e-9, -1e-4] {
        let lean = half_angle + turn;
        let normal = Vec3::new(lean.cos(), 0.0, lean.sin());
        let origin = Point3::new(0.0, 0.0, 0.3);
        cut_exactly(&plane(origin, normal), &cone, (0.0, 2.0), 1);
    }
}

/// A cone whose rows run past its tip is cut on both sides of it.
#[test]
fn both_halves_of_a_cone_are_cut() {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle: 0.5,
    };
    let cut = plane(Point3::new(0.2, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let tol = Tolerance::default();
    let found = intersect_surfaces(
        &cut,
        ACROSS.0,
        ACROSS.1,
        &cone,
        (0.0, TAU),
        (-2.0, 2.0),
        &tol,
    )
    .expect("cut");
    assert_eq!(found.intersections.len(), 2);
}

/// A long ellipse is written as far as the rows go, or as its two halves.
/// Recorded failing state: the whole of it took more than the 4,096 pieces a
/// pcurve may have, and it was marched.
#[test]
fn a_long_ellipse_is_written_from_its_tips() {
    let half_angle = 0.14057662_f64;
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle,
    };
    let lean = half_angle + 5.0e-5;
    let normal = Vec3::new(lean.cos(), 0.0, lean.sin());
    for (height, arcs) in [(1.0e-3, 2), (0.05, 1)] {
        let origin = Point3::new(0.0, 0.0, height);
        cut_exactly(&plane(origin, normal), &cone, (0.0, 2.5), arcs);
    }
}
