use super::super::super::pair_oracle::Draw;
use super::super::tests::{Make, agrees_everywhere_by, ball, cone, cylinder, given_twice, ring};
use super::*;
use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;

fn agrees(other: Make, seed: u64) {
    agrees_everywhere_by(sweep_ring, ring, other, seed, 60);
}

#[test]
fn a_ring_and_a_cylinder_meet_anywhere() {
    agrees(cylinder, 21);
}

#[test]
fn a_ring_and_a_cone_meet_anywhere() {
    agrees(cone, 22);
}

#[test]
fn a_ring_and_a_ball_meet_anywhere() {
    agrees(ball, 23);
}

/// A cylinder inside the tube, half as thick, lying along the ring's
/// outermost circle: the two bend past each other both ways, so they cross
/// where they touch. Half the resolution off it their branches would pass
/// each other by with nothing between them (FT-V 10116236): they are one
/// place, and four arms leave it. Two resolutions off they are apart.
#[test]
fn branches_within_the_resolution_of_crossing_cross() {
    let turn = (0.0, TAU);
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        major_radius: 3.0e-3,
        minor_radius: 1.0e-3,
    };
    let tolerance = Tolerance::default();
    for (off, arms) in [
        (-2.0, 0),
        (-0.9, 4),
        (-0.5, 4),
        (0.0, 4),
        (0.5, 4),
        (0.9, 4),
        (2.0, 0),
    ] {
        let cylinder = SurfaceGeometry::Cylinder {
            origin: Point3::new(3.5e-3 + off * tolerance.linear(), -5.0e-3, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: 0.5e-3,
        };
        let windows = ((turn, turn), (turn, (0.0, 1.0e-2)));
        for swapped in [false, true] {
            let pair = [(&ring, windows.0), (&cylinder, windows.1)];
            let (a, b) = if swapped {
                (pair[1], pair[0])
            } else {
                (pair[0], pair[1])
            };
            let found = sweep_ring(a, b, &tolerance).expect("swept");
            let touch = Point3::new(4.0e-3, 0.0, 0.0);
            let mut met = 0;
            for i in &found {
                let SurfaceSurfaceIntersection::Curve(c) = i else {
                    panic!("a curve");
                };
                let c = &c.curve_3d;
                let (t0, t1) = c.parameter_range();
                for t in [t0, t1] {
                    met +=
                        usize::from(c.point_at(t).distance_to(&touch) < 1.1 * tolerance.linear());
                }
                for k in 0..=2000 {
                    let p = c.point_at(t0 + (t1 - t0) * f64::from(k) / 2000.0);
                    let apart = gap(&ring, p).max(gap(&cylinder, p));
                    assert!(apart < 0.62 * tolerance.linear(), "{off}: {apart:e}");
                }
            }
            assert_eq!(met, arms, "{off} {swapped}: {} curves", found.len());
        }
    }
}

/// A cone through a ring's side meets it in two loops. Over some cells all of
/// a circle's roots stand in one doubtful run of brackets, which was looked at
/// over more than a turn and gave its roots twice: one loop came out twice and
/// the other three times round (corpus FT-X 1031).
#[test]
fn roots_are_told_apart_once_round_the_circle() {
    let unit = |x, y, z| {
        let along = Vec3::new(x, y, z);
        along * (1.0 / along.length())
    };
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(-3.096044, -2.440820, 0.232181),
        axis: unit(0.900289, 0.138501, 0.412668),
        half_angle: 0.305878,
    };
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.263923, -1.924453, 1.771296),
        axis: unit(-0.747146, -0.449067, -0.490010),
        major_radius: 1.6,
        minor_radius: 0.6,
    };
    let turn = (0.0, TAU);
    let (a, b) = ((&ring, (turn, turn)), (&cone, (turn, (0.0, 6.0))));
    let found = sweep_ring(a, b, &Tolerance::default()).expect("swept");
    let closed = |i: &SurfaceSurfaceIntersection| matches!(i, SurfaceSurfaceIntersection::Curve(c) if c.is_closed);
    assert_eq!((found.len(), given_twice(&found)), (2, 0));
    assert!(found.iter().all(closed));
}

/// The circles round the tube and those about the axis find the same curves.
#[test]
fn either_family_of_circles_finds_the_curves() {
    let tolerance = Tolerance::default();
    let (mut both, mut met) = (0, 0);
    for other in [cylinder as Make, cone, ball] {
        let mut draw = Draw::new(31);
        for i in 0..60 {
            let (a, b) = (ring(&mut draw), other(&mut draw));
            let by = |family: Family| {
                let circles = Circles::of(family, &a.0, &b.0).expect("circles");
                curves(circles, (&a.0, a.1), (&b.0, b.1), &tolerance, false)
            };
            let (Ok(one), Ok(two)) = (by(Family::RoundTheTube), by(Family::AboutTheAxis)) else {
                continue;
            };
            both += 1;
            met += usize::from(!one.is_empty());
            assert_eq!(one.len(), two.len(), "pair {i}\n{:?}\n{:?}", a.0, b.0);
            assert_eq!(given_twice(&two), 0, "pair {i}\n{:?}\n{:?}", a.0, b.0);
        }
    }
    println!("{both} {met}");
    assert!(
        both > 150 && met > 80,
        "{both} answered by both, {met} meet"
    );
}
