use super::*;
use crate::geometry::nurbs_surface::NurbsSurface;

/// The unit square in z = 0, u along x and v along y.
fn square() -> NurbsSurface {
    NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ],
        num_u: 2,
        num_v: 2,
        weights: vec![1.0; 4],
    }
}

/// A point beside the v = 0 edge: its foot there is the nearest point
/// (the residual square to the edge, leaving across it); a foot short
/// along the edge, or one inside the domain, is not.
#[test]
fn an_edge_foot_is_stationary_only_where_square_to_the_edge() {
    let s = square();
    let p = Point3::new(0.4, -0.3, 0.2);
    let at = |c: (f64, f64)| p - s.point_at(c.0, c.1);
    let bound = at((0.4, 0.0)).length();
    assert!(edge_foot_stationary(&s, (0.4, 0.0), at((0.4, 0.0)), bound));
    assert!(!edge_foot_stationary(
        &s,
        (0.38, 0.0),
        at((0.38, 0.0)),
        bound
    ));
    assert!(!edge_foot_stationary(&s, (0.4, 0.1), at((0.4, 0.1)), bound));
    // On the far side the residual points into the domain: no minimum.
    let inside = Point3::new(0.4, 0.3, 0.2);
    let r = inside - s.point_at(0.4, 0.0);
    assert!(!edge_foot_stationary(&s, (0.4, 0.0), r, r.length()));
}

/// A ball over a saddle-shaped biquadratic sheet: where the ball's
/// point projects inside the sheet the closed-form gradient of the gap
/// is its central differences (to their own error), and where it
/// projects onto the sheet's edge there is none (PK-1284).
#[test]
fn the_closed_form_gap_gradient_is_the_gaps_differences() {
    let mut control_points = Vec::new();
    let z = [[0.0, 0.3, 0.0], [0.3, -0.4, 0.3], [0.0, 0.3, 0.0]];
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            control_points.push(Point3::new(2.0 * i as f64 - 2.0, 2.0 * j as f64 - 2.0, h));
        }
    }
    let sheet = SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points,
        num_u: 3,
        num_v: 3,
        weights: vec![1.0; 9],
    });
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.3, -0.2, 1.4),
        radius: 1.0,
        axis: crate::geometry::Vec3::Z,
    };
    let gap = Gap {
        s2: &sheet,
        w2: ((0.0, 1.0), (0.0, 1.0)),
    };
    let w = ball.parameter_range();
    let walk = Walk {
        s1: &ball,
        gap: &gap,
        w,
    };
    for &(u, v) in &[(0.7, 2.6), (2.0, 2.9), (4.1, 2.3), (5.5, 2.75)] {
        let (_, a) = walk.anchor(u, v).expect("an anchor");
        let (gu, gv) = a
            .slope
            .expect("an interior foot has a closed-form gradient");
        let h = 1e-5;
        let d = |f: &dyn Fn(f64) -> f64| (f(h) - f(-h)) / (2.0 * h);
        let du = d(&|t| walk.g(u + t, v).expect("a gap"));
        let dv = d(&|t| walk.g(u, v + t).expect("a gap"));
        assert!(
            (gu - du).abs() < 1e-6 && (gv - dv).abs() < 1e-6,
            "({u}, {v}): ({gu}, {gv}) vs ({du}, {dv})"
        );
    }
    // A foot on the sheet's edge is a constrained minimum: no closed form.
    assert!(walk.slope(0.7, 2.6, (1.0, 0.5)).is_none());
    assert!(walk.slope(0.7, 2.6, (0.3, 0.0)).is_none());
    assert!(walk.slope(0.7, 2.6, (0.3, 0.5)).is_some());
}
