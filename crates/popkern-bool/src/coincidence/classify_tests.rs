//! Tests for how two coincident faces' normals are compared.

use super::*;
use popkern_core::geometry::NurbsSurface;

const RADIUS: f64 = 0.01;

fn at(turn: f64) -> Point3 {
    let (s, c) = turn.to_radians().sin_cos();
    Point3::new(RADIUS * c, RADIUS * s, 0.0)
}

/// A strip bent round the z axis over sixths of a turn `from` to `to`: a
/// parabola to each, so the strip goes its own way past its ends.
fn strip(from: usize, to: usize) -> SurfaceGeometry {
    let spans = to - from;
    let mut points = Vec::new();
    for k in 0..=2 * spans {
        let p = at(60.0 * from as f64 + 30.0 * k as f64);
        let out = [1.0, 30f64.to_radians().cos()][k % 2];
        for z in [0.0, RADIUS] {
            points.push(Point3::new(p.x / out, p.y / out, z));
        }
    }
    let mut knots_u = vec![0.0; 3];
    for k in 1..spans {
        knots_u.extend([k as f64; 2]);
    }
    knots_u.extend([spans as f64; 3]);
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        weights: vec![1.0; points.len()],
        control_points: points,
        num_u: 2 * spans + 1,
        num_v: 2,
    })
}

/// Two strips share a sixth of a turn at their ends. The middle of the long
/// one is past the other's end, where the nearest point's normal lies along
/// neither's: compared there alone, strips facing one way read undecided.
#[test]
fn normals_are_compared_where_both_strips_are() {
    let (long, short) = (strip(0, 5), strip(4, 6));
    let middles = [long.point_at(2.5, 0.5), short.point_at(1.5, 0.5)];
    let ends = [&long, &short].map(|s| {
        let ((u0, u1), _) = s.parameter_range();
        [s.point_at(u0, 0.0), s.point_at(u1, 0.0)]
    });
    let tolerance = Tolerance::default();
    let shared = normals_agree(&long, &short, middles, &tolerance, || ends.concat());
    assert!(shared.is_some_and(|a| a > 0.999), "{shared:?}");
    // The middle alone does not say.
    let alone = normals_agree(&long, &short, [middles[0]; 2], &tolerance, Vec::new);
    assert!(
        alone.is_some_and(|a| a < std::f64::consts::FRAC_1_SQRT_2),
        "{alone:?}"
    );
}
