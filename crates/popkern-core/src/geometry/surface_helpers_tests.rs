use super::*;
use crate::geometry::nurbs_surface::NurbsSurface;

/// A flat parallelogram: x = 2u + v, y = v, z = 0 over [0, 1]², its
/// parameter directions skewed.
fn skewed_patch() -> NurbsSurface {
    NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
        ],
        num_u: 2,
        num_v: 2,
        weights: vec![1.0; 4],
    }
}

/// A point beyond the v = 0 edge projects to its nearest point on the
/// edge: with v held at its bound, u moves alone. The joint step kept
/// the unconstrained u (0.55, where 2u + v reaches the point's x with v
/// below the domain) once v was clamped, 0.25 off the edge's nearest
/// point (negative control: without the active set the foot is u 0.55).
#[test]
fn a_point_beyond_an_edge_projects_to_the_edge_nearest_point() {
    let patch = skewed_patch();
    let point = Point3::new(0.6, -0.5, 0.3);
    let (u, v) =
        closest_point_from_seeds(&patch, &point, &[(0.8, 0.5)], (false, false), 1).expect("a foot");
    assert!(v.abs() < 1e-12, "v {v}");
    assert!((u - 0.3).abs() < 1e-9, "u {u}");
}

/// The selected seeds are a stable sort's first `keep`, in its order:
/// points on a coarse lattice give many equal distances, so ties must
/// keep seed order. Ranking by distance alone, or by an unstable sort,
/// reorders the ties and fails here.
#[test]
fn nearest_seeds_keep_what_a_stable_sort_keeps() {
    use crate::geometry::Point3;
    let mut state = 11u64;
    let mut next = |n: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) % n
    };
    for case in 0..300 {
        let count = [1usize, 2, 6, 7, 40, 300][case % 6];
        let points: Vec<Point3> = (0..count)
            .map(|_| Point3::new(next(4) as f64, next(4) as f64, next(3) as f64))
            .collect();
        let seeds: Vec<(f64, f64)> = (0..count).map(|i| (i as f64, -(i as f64))).collect();
        let query = Point3::new(1.0, 2.0, 1.0);
        let keep = [1usize, 2, 6, 50][case % 4];
        let mut stable: Vec<(f64, (f64, f64))> = points
            .iter()
            .zip(&seeds)
            .map(|(q, &s)| (q.distance_to(&query), s))
            .collect();
        stable.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        stable.truncate(keep);
        let want: Vec<(f64, f64)> = stable.into_iter().map(|(_, s)| s).collect();
        assert_eq!(
            super::nearest_seeds(&query, &seeds, &points, keep),
            want,
            "case {case}"
        );
    }
}
