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
    let s = SurfaceGeometry::Nurbs(square());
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
        periods: (None, None),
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

/// A cylinder made as a closed clamped NURBS crosses a wider one lying
/// across it at their touch, 1e-7 beside its seam: walked to from either
/// side of the seam, the touch is one point. Held at the seam, the walk
/// from the far side stopped 1e-7 short of it, and the two loops of the
/// crossing ended at two points (corpus BB-V 21210).
#[test]
fn a_touch_beside_a_closed_charts_seam_is_one_point_from_either_side() {
    let mut control_points = Vec::new();
    let mut weights = Vec::new();
    let ring = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    for (i, (x, y)) in ring.into_iter().enumerate() {
        for z in [-1.0, 1.0] {
            control_points.push(Point3::new(x, y, z));
            weights.push([1.0, std::f64::consts::FRAC_1_SQRT_2][i % 2]);
        }
    }
    let rod = SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        num_u: 9,
        num_v: 2,
        weights,
    });
    let beside = 1e-7_f64;
    let touch = Point3::new(beside.pcos(), -beside.psin(), 0.0);
    let wide = SurfaceGeometry::Cylinder {
        origin: Point3::new(-touch.x, -touch.y, 0.0),
        axis: crate::geometry::Vec3::new(-touch.y, touch.x, 0.0),
        radius: 2.0,
    };
    let windows = (
        rod.parameter_range(),
        ((0.0, std::f64::consts::TAU), (-3.0, 3.0)),
    );
    let scale = super::super::ContactScale {
        linear: 1e-8,
        extent: 1.0,
    };
    for u in [0.001, 0.01, 0.99, 0.999] {
        let seed = (u, 0.501);
        let found =
            super::super::contact_from((&rod, windows.0), (&wide, windows.1), seed, 1e-6, scale)
                .expect("the touch");
        let off = found.point.distance_to(&touch);
        assert!(off < 1e-9, "from u = {u}: {off:.1e} off");
    }
}
