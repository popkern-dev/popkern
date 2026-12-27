//! A pair that crosses many times gives every crossing, and each curve
//! says how it was made and how it ended.

use super::*;
use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_account::{
    CLOSED_ENDS, CurveCertainty, CurveEnd, CurveMethod, EDGE_TO_EDGE,
};
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::surface_kind::SurfaceKind;

/// A corrugated sheet 0.1 long whose section crosses z = 0 `crossings`
/// times, its ridges leaning along v so no row of the net is level.
fn corrugated(crossings: usize) -> SurfaceGeometry {
    let n = crossings + 1;
    let mut control_points = Vec::new();
    for i in 0..n {
        for j in 0..2 {
            let x = 0.1 * i as f64 / (n - 1) as f64;
            let z = if i % 2 == 0 { 2.0e-3 } else { -2.0e-3 };
            let lean = j as f64;
            control_points.push(Point3::new(
                x + 1.0e-3 * lean,
                0.02 * lean,
                z * (1.0 + 0.1 * lean),
            ));
        }
    }
    let spans = n - 2;
    let mut knots_u = vec![0.0; 3];
    knots_u.extend((1..spans).map(|k| k as f64 / spans as f64));
    knots_u.extend([1.0; 3]);
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        weights: vec![1.0; control_points.len()],
        control_points,
        num_u: n,
        num_v: 2,
    })
}

fn crossings_found(crossings: usize) -> usize {
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let window = (-0.2, 0.2);
    let found = intersect_surfaces(
        &corrugated(crossings),
        (0.0, 1.0),
        (0.0, 1.0),
        &plane,
        window,
        window,
        &Tolerance::default(),
    )
    .unwrap();
    found
        .intersections
        .iter()
        .filter(|i| matches!(i, SurfaceSurfaceIntersection::Curve(_)))
        .count()
}

#[test]
fn every_crossing_of_a_corrugated_sheet_is_found() {
    let counts = [3, 19, 21, 40].map(|n| (n, crossings_found(n)));
    assert_eq!(counts, [(3, 3), (19, 19), (21, 21), (40, 40)]);
}

/// The curves of `a` and `b` over their windows.
fn curves(
    (a, wa): (&SurfaceGeometry, SurfaceWindowRange),
    (b, wb): (&SurfaceGeometry, SurfaceWindowRange),
) -> Vec<CurveOnSurface> {
    let met = intersect_surfaces(a, wa.0, wa.1, b, wb.0, wb.1, &Tolerance::default()).unwrap();
    let curve = |i| match i {
        SurfaceSurfaceIntersection::Curve(c) => Some(*c),
        SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
    };
    met.intersections.into_iter().filter_map(curve).collect()
}

type SurfaceWindowRange = ((f64, f64), (f64, f64));

/// A spline sheet 0.1 square standing along z, bowed across x: no exact
/// answer covers it, so a cone meets it by marching.
fn sheet(offset: f64) -> SurfaceGeometry {
    let at = |i: usize, j: usize| {
        let (x, z) = (0.05 * (i as f64 - 1.0), 0.05 * j as f64);
        // Bowed across x, so it is no plane.
        Point3::new(x, offset + 4.0 * x * x, z - 0.05)
    };
    let control_points = (0..3).flat_map(|i| (0..3).map(move |j| at(i, j)));
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        weights: vec![1.0; 9],
        control_points: control_points.collect(),
        num_u: 3,
        num_v: 3,
    })
}

#[test]
fn a_curve_reaching_a_cones_tip_is_given_up_to_it() {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle: 0.4,
    };
    // The bowed sheet's middle control row pulls it 1.0e-2 / 2 off its
    // net's line at x = 0: stand it so that it passes through the tip.
    let through = sheet(-5.0e-3);
    let SurfaceGeometry::Nurbs(n) = &through else {
        unreachable!()
    };
    let middle = n.point_at(0.5, 0.5);
    let through = sheet(-5.0e-3 - middle.y);
    let found = curves(
        (&cone, ((0.0, std::f64::consts::TAU), (0.0, 0.05))),
        (&through, ((0.0, 1.0), (0.0, 1.0))),
    );
    let reach = Tolerance::default().linear_reach();
    let tip = Point3::new(0.0, 0.0, 0.0);
    let mut at_tip = 0;
    for c in &found {
        let (t0, t1) = c.curve_3d.parameter_range();
        for (t, end) in [t0, t1].into_iter().zip(c.account.ends) {
            if c.curve_3d.point_at(t).distance_to(&tip) <= reach {
                assert_eq!(end, CurveEnd::SingularPoint);
                at_tip += 1;
            }
        }
    }
    assert_eq!((found.len(), at_tip), (2, 2), "an arm each side of the tip");
}

#[test]
fn a_marched_curve_says_so_and_how_near_it_is() {
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let window = ((-0.2, 0.2), (-0.2, 0.2));
    let found = curves((&corrugated(3), ((0.0, 1.0), (0.0, 1.0))), (&plane, window));
    assert_eq!(found.len(), 3);
    for c in &found {
        let CurveCertainty::Certified { within } = c.account.certainty else {
            panic!("{:?}", c.account);
        };
        assert!(within <= Tolerance::default().linear(), "{within:e}");
        assert_eq!(c.account.method, CurveMethod::March);
        assert_eq!(
            c.account.between,
            Some([SurfaceKind::Nurbs, SurfaceKind::Plane])
        );
        assert_eq!(c.account.ends, EDGE_TO_EDGE);
    }
}

#[test]
fn an_exact_circle_says_it_is_closed_and_exact() {
    let ball = |z: f64| SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, z),
        radius: 0.01,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let window = ((0.0, std::f64::consts::TAU), (0.0, std::f64::consts::PI));
    let found = curves((&ball(0.0), window), (&ball(0.01), window));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].account.certainty, CurveCertainty::Exact);
    assert_eq!(found[0].account.ends, CLOSED_ENDS);
    let kinds = Some([SurfaceKind::Sphere, SurfaceKind::Sphere]);
    assert_eq!(found[0].account.between, kinds);
}
