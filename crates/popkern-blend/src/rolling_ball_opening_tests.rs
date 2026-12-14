//! The balls and ridges of corners whose rounds are written by hand.

use super::*;
use popkern_core::geometry::NurbsCurve;

/// The rounds of a corner at the origin with face normals `normals` (in
/// cyclic order, pointing out of the material), radius `r`.
fn rounds(normals: &[[f64; 3]], r: f64) -> Vec<FilletSurfaceResult> {
    let unit = |v: [f64; 3]| Vec3::new(v[0], v[1], v[2]).normalized().unwrap();
    let n = normals.len();
    (0..n)
        .map(|k| {
            let (a, b) = (unit(normals[k]), unit(normals[(k + 1) % n]));
            let axis = a.cross(&b).normalized().unwrap();
            // The axis point with a·x = b·x = -r.
            let origin = Point3::new(0.0, 0.0, 0.0) + (a + b) * (-r / (1.0 + a.dot(&b)));
            let rail = |m: Vec3| NurbsCurve {
                degree: 1,
                knots: vec![0.0, 0.0, 1.0, 1.0],
                control_points: vec![origin + m * r, origin + m * r + axis * 5.0],
                weights: vec![1.0, 1.0],
            };
            FilletSurfaceResult {
                surface: SurfaceGeometry::Cylinder {
                    origin,
                    axis,
                    radius: r,
                },
                trim_curve_1: rail(a),
                trim_curve_2: rail(b),
                continuity_downgrade: None,
            }
        })
        .collect()
}

/// The sloping faces of a pyramid of half sides `a`, `b` and height `h`.
fn pyramid(a: f64, b: f64, h: f64) -> Vec<[f64; 3]> {
    vec![[h, 0.0, a], [0.0, h, b], [-h, 0.0, a], [0.0, -h, b]]
}

#[test]
fn three_faces_hold_one_ball() {
    let opening = CornerOpening::of(
        &rounds(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 0.5),
        1e-9,
    )
    .unwrap();
    assert_eq!((opening.balls.len(), opening.ridges.len()), (1, 0));
    let c = opening.balls[0].center;
    assert!(c.distance_to(&Point3::new(-0.5, -0.5, -0.5)) < 1e-12);
}

#[test]
fn a_square_pyramids_apex_holds_one_ball_on_four_faces() {
    let opening = CornerOpening::of(&rounds(&pyramid(10.0, 10.0, 12.0), 1.0), 1e-9).unwrap();
    assert_eq!((opening.balls.len(), opening.ridges.len()), (1, 0));
    assert_eq!(opening.balls[0].touches, vec![0, 1, 2, 3]);
}

/// brep-bench fillet/rectangular-pyramid-all-edges: balls at x = ±x′,
/// z = -3√5/2 below the apex, x′ = (5√5 − √61)/4, joined along the ridge.
#[test]
fn a_rectangular_pyramids_apex_splits_in_two_balls() {
    let opening = CornerOpening::of(&rounds(&pyramid(10.0, 6.0, 12.0), 1.5), 1e-9).unwrap();
    assert_eq!((opening.balls.len(), opening.ridges.len()), (2, 1));
    let x = (5.0 * 5f64.sqrt() - 61f64.sqrt()) / 4.0;
    for ball in &opening.balls {
        let want = Point3::new(x.copysign(ball.center.x), 0.0, -1.5 * 5f64.sqrt());
        assert!(ball.center.distance_to(&want) < 1e-12, "{ball:?}");
        assert_eq!(ball.touches.len(), 3);
    }
    // The ridge rolls between the two long faces, normal to ±y.
    for s in opening.ridges[0].supports {
        assert!(opening.supports[s].normal.x.abs() < 1e-12);
    }
    // Two rounds end at each ball.
    let ends = opening.end_ball.iter().filter(|&&b| b == 0).count();
    assert_eq!(ends, 2);
}

/// Six faces of a stretched hexagon: the long faces' feet run over more
/// than one ridge.
#[test]
fn a_stretched_hexagons_apex_holds_a_chain_of_balls() {
    let normals = [
        [0.2, 1.0, 1.0],
        [1.0, 0.4, 0.5],
        [1.0, -0.4, 0.5],
        [0.2, -1.0, 1.0],
        [-1.0, -0.4, 0.5],
        [-1.0, 0.4, 0.5],
    ];
    let opening = CornerOpening::of(&rounds(&normals, 1.0), 1e-9).unwrap();
    assert_eq!(opening.ridges.len() + 1, opening.balls.len());
    for k in 0..6 {
        let s = (k + 1) % 6;
        let path = opening.path_on(s, opening.end_ball[k], opening.end_ball[s]);
        assert!(path.is_ok(), "{path:?}");
    }
    // Every ball clears every face by the radius.
    for ball in &opening.balls {
        for s in &opening.supports {
            let d = s.offset - s.normal.dot(&(ball.center - Point3::new(0.0, 0.0, 0.0)));
            assert!(d >= 1.0 - 1e-9);
        }
    }
}

#[test]
fn a_corner_missing_a_round_is_refused() {
    let mut short = rounds(&pyramid(10.0, 6.0, 12.0), 1.0);
    short.pop();
    assert!(CornerOpening::of(&short, 1e-9).is_err());
}

#[test]
fn unequal_radii_are_refused() {
    let mut mixed = rounds(&pyramid(10.0, 6.0, 12.0), 1.0);
    let SurfaceGeometry::Cylinder { radius, .. } = &mut mixed[2].surface else {
        panic!("a round");
    };
    *radius = 1.1;
    assert!(CornerOpening::of(&mixed, 1e-9).is_err());
}
