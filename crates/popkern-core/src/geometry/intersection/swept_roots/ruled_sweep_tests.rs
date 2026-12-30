use super::super::pair_oracle::{Draw, furthest_from_curves, shared_points};
use super::*;
use crate::geometry::Vec3;
use crate::geometry::curve::CurveEval;
use std::f64::consts::{PI, TAU};

const ALL_ROUND: (f64, f64) = (0.0, TAU);

pub(super) fn cylinder(draw: &mut Draw) -> (SurfaceGeometry, Window) {
    let surface = SurfaceGeometry::Cylinder {
        origin: draw.point(1.0),
        axis: draw.direction(),
        radius: draw.between(0.2, 1.2),
    };
    (surface, (ALL_ROUND, (-3.0, 3.0)))
}

pub(super) fn cone(draw: &mut Draw) -> (SurfaceGeometry, Window) {
    let surface = SurfaceGeometry::Cone {
        apex: draw.point(2.0),
        axis: draw.direction(),
        half_angle: draw.between(0.1, 1.2),
    };
    (surface, (ALL_ROUND, (0.05, 2.5)))
}

pub(super) fn ball(draw: &mut Draw) -> (SurfaceGeometry, Window) {
    let surface = SurfaceGeometry::Sphere {
        center: draw.point(1.0),
        axis: draw.direction(),
        radius: draw.between(0.3, 1.5),
    };
    (surface, (ALL_ROUND, (0.0, PI)))
}

pub(super) fn ring(draw: &mut Draw) -> (SurfaceGeometry, Window) {
    let minor = draw.between(0.1, 0.6);
    let surface = SurfaceGeometry::Torus {
        center: draw.point(1.0),
        axis: draw.direction(),
        major_radius: minor + draw.between(0.05, 1.0),
        minor_radius: minor,
    };
    (surface, (ALL_ROUND, ALL_ROUND))
}

pub(super) type Make = fn(&mut Draw) -> (SurfaceGeometry, Window);

/// Every point the oracle finds lies on a curve, both ways round, and the
/// curves are the same whichever surface is named first.
fn agrees_everywhere(first: Make, second: Make, seed: u64, pairs: usize) {
    agrees_everywhere_by(sweep_lines, first, second, seed, pairs);
}

type Solve = fn(
    (&SurfaceGeometry, Window),
    (&SurfaceGeometry, Window),
    &Tolerance,
) -> Result<Vec<SurfaceSurfaceIntersection>, SweepDeclined>;

/// How many of the curves lie along one before them.
pub(super) fn given_twice(found: &[SurfaceSurfaceIntersection]) -> usize {
    let along = |k: usize| {
        let SurfaceSurfaceIntersection::Curve(c) = &found[k] else {
            return false;
        };
        let (t0, t1) = c.curve_3d.parameter_range();
        let points: Vec<Point3> = [0.21, 0.52, 0.83]
            .iter()
            .map(|x| c.curve_3d.point_at(t0 + (t1 - t0) * x))
            .collect();
        (0..k).any(|j| furthest_from_curves(&points, &found[j..=j]) < 1e-7)
    };
    (0..found.len()).filter(|&k| along(k)).count()
}

pub(super) fn agrees_everywhere_by(
    solve: Solve,
    first: Make,
    second: Make,
    seed: u64,
    pairs: usize,
) {
    let tolerance = Tolerance::default();
    let mut draw = Draw::new(seed);
    let mut met = 0;
    for i in 0..pairs {
        let (a, b) = (first(&mut draw), second(&mut draw));
        let found = solve((&a.0, a.1), (&b.0, b.1), &tolerance)
            .unwrap_or_else(|e| panic!("pair {i}: {e}\n{:?}\n{:?}", a.0, b.0));
        let other = solve((&b.0, b.1), (&a.0, a.1), &tolerance).expect("the other way");
        assert_eq!(found.len(), other.len(), "pair {i}");
        let mut points = shared_points((&a.0, a.1), (&b.0, b.1), 24);
        points.extend(shared_points((&b.0, b.1), (&a.0, a.1), 24));
        met += usize::from(!points.is_empty());
        let off = furthest_from_curves(&points, &found);
        assert!(off < 2e-8, "pair {i}: {off:e} off\n{:?}\n{:?}", a.0, b.0);
        assert_eq!(given_twice(&found), 0, "pair {i}\n{:?}\n{:?}", a.0, b.0);
    }
    assert!(met * 3 > pairs, "{met} of {pairs} meet");
}

#[test]
fn a_cylinder_and_a_cone_meet_anywhere() {
    agrees_everywhere(cylinder, cone, 11, 60);
}

#[test]
fn two_cones_meet_anywhere() {
    agrees_everywhere(cone, cone, 12, 60);
}

#[test]
fn a_cone_and_a_ball_meet_anywhere() {
    agrees_everywhere(cone, ball, 13, 60);
}

#[test]
fn a_cylinder_and_a_ball_meet_anywhere() {
    agrees_everywhere(cylinder, ball, 14, 60);
}

#[test]
fn two_cylinders_meet_anywhere() {
    agrees_everywhere(cylinder, cylinder, 15, 60);
}

/// A rod's wall through a cone's tip: the branches end on the tip.
#[test]
fn a_wall_through_a_tip_ends_its_branches_there() {
    let rod = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.5, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 0.5,
    };
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 1.0, 0.0),
        half_angle: 0.6,
    };
    let (a, b) = ((ALL_ROUND, (-2.0, 2.0)), (ALL_ROUND, (0.0, 3.0)));
    let found = sweep_lines((&rod, a), (&cone, b), &Tolerance::default()).expect("swept");
    let tips = found
        .iter()
        .filter_map(|i| match i {
            SurfaceSurfaceIntersection::Curve(c) => Some(c),
            SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
        })
        .flat_map(|c| {
            let (t0, t1) = c.curve_3d.parameter_range();
            [c.curve_3d.point_at(t0), c.curve_3d.point_at(t1)]
        })
        .filter(|p| p.distance_to(&Point3::new(0.0, 0.0, 0.0)) < 1e-9)
        .count();
    assert_eq!(tips, 2 * found.len(), "each begins and ends on the tip");
    assert!(tips > 0);
}

/// A wall standing just past a cone's tip cuts its other half in a small
/// ring, and the half asked for nowhere (CF-X3 6816: a ring 6e-5 long past
/// the tip cut a body that does not reach there). Asked of both halves, the
/// ring is found.
#[test]
fn a_ring_past_a_tip_is_not_on_the_half_asked_for() {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle: 0.4,
    };
    let wall = SurfaceGeometry::Cylinder {
        origin: Point3::new(-5.0, 0.0, -1.0e-2 - 5.0),
        axis: Vec3::new(1.0, 0.0, 0.0),
        radius: 5.0,
    };
    let turn = (0.0, std::f64::consts::TAU);
    let tolerance = Tolerance::default();
    for first in [true, false] {
        let found = |lo: f64| {
            let (c, w) = ((&cone, (turn, (lo, 1.0))), (&wall, (turn, (0.0, 10.0))));
            let (a, b) = if first { (c, w) } else { (w, c) };
            sweep_lines(a, b, &tolerance).expect("swept").len()
        };
        assert_eq!((found(0.0), found(-1.0)), (0, 1), "the cone first: {first}");
    }
}

/// A pipe inside a ball touches it at the ball's pole, all but 5e-9 of it, and
/// crosses there: a figure of eight, both loops of it through the pole. Held
/// to a share of the resolution beside the pole no curve was near enough, and
/// the pair was left to marching, which gave one loop twice (corpus YS-V 381).
#[test]
fn a_crossing_within_the_resolution_of_a_pole_goes_through_it() {
    let pipe = SurfaceGeometry::Cylinder {
        origin: Point3::new(-5.0, 0.0, 0.2),
        axis: Vec3::new(1.0, 0.0, 0.0),
        radius: 1.2,
    };
    let tolerance = Tolerance::default();
    for (x, y) in [
        (5.0e-9, 0.0),
        (0.0, 5.0e-9),
        (3.0e-9, 4.0e-9),
        (-8.0e-9, 2.0e-9),
    ] {
        let ball = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(x / 1.4, y / 1.4, 1.0),
            radius: 1.4,
        };
        let windows = ((ALL_ROUND, (0.0, 10.0)), (ALL_ROUND, (0.0, PI)));
        let found = sweep_lines((&pipe, windows.0), (&ball, windows.1), &tolerance);
        let found = found.unwrap_or_else(|e| panic!("{x:e} {y:e}: {e}"));
        assert_eq!((found.len(), given_twice(&found)), (2, 0), "{x:e} {y:e}");
        for i in &found {
            let SurfaceSurfaceIntersection::Curve(c) = i else {
                panic!("a curve");
            };
            let (t0, t1) = c.curve_3d.parameter_range();
            for k in 0..=2000 {
                let p = c.curve_3d.point_at(t0 + (t1 - t0) * f64::from(k) / 2000.0);
                let apart = gap(&pipe, p).max(gap(&ball, p));
                assert!(apart <= tolerance.linear_reach(), "{x:e} {y:e}: {apart:e}");
            }
        }
    }
}
