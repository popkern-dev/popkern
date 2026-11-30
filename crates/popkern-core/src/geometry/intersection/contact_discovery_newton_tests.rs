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
