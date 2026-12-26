use super::*;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::attempt::with_forced_decline;
use crate::geometry::nurbs_surface::NurbsSurface;
use popkern_math::PortableMath;

const R: f64 = 1e-8;

/// A surface moved by a distance.
type Make<'a> = Box<dyn Fn(f64) -> SurfaceGeometry + 'a>;

/// [`surfaces_lie`], out of the way of the test that forces rungs to
/// decline: that acts on every thread.
fn unforced(a: &Area<'_>, b: &Area<'_>, reach: f64) -> Placed {
    with_forced_decline(&[], || surfaces_lie(a, b, reach))
}

fn cover(_: (f64, f64)) -> bool {
    true
}

/// A window of `surface` as a face's area.
fn area<'a>(surface: &'a SurfaceGeometry, window: Window) -> Area<'a> {
    let ((u0, u1), (v0, v1)) = window;
    let at = |k: usize, n: usize, lo: f64, hi: f64| lo + (hi - lo) * k as f64 / n as f64;
    let points: Vec<Point3> = (0..=16)
        .flat_map(|i| (0..=16).map(move |j| (i, j)))
        .map(|(i, j)| surface.point_at(at(i, 16, u0, u1), at(j, 16, v0, v1)))
        .collect();
    let boundary = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .iter()
        .map(|(u, v)| surface.point_at(*u, *v))
        .collect();
    Area {
        surface,
        window,
        reach_box: Aabb::from_points(&points).expect("points"),
        boundary,
        covers: &cover,
    }
}

fn plane(z: f64, tilt: f64) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, z),
        normal: Vec3::new(-tilt.psin(), 0.0, tilt.pcos()),
        u_axis: Vec3::new(tilt.pcos(), 0.0, tilt.psin()),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

fn cylinder(x: f64, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: Point3::new(x, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius,
    }
}

fn ball_at(center: Point3, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center,
        radius,
        axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

const SQUARE: Window = ((-0.05, 0.05), (-0.05, 0.05));

#[test]
fn planes_are_one_place_by_their_gap_over_the_area() {
    let near = plane(0.8 * R, 0.0);
    let far = plane(1.2 * R, 0.0);
    let base = plane(0.0, 0.0);
    let read = |s: &SurfaceGeometry| unforced(&area(&base, SQUARE), &area(s, SQUARE), R);
    let one = read(&near);
    assert_eq!(one.found, SamePlaceRung::Numbers);
    assert!((one.same().expect("one place") - 0.8 * R).abs() < 1e-15);
    assert!(matches!(read(&far).lie, Lie::Apart { gap, .. } if (gap - 1.2 * R).abs() < 1e-15));
}

/// Two planes a millionth of a turn apart are one place over a millimetre
/// and two over a tenth of a metre.
#[test]
fn a_tilt_counts_by_the_size_of_the_area() {
    let (flat, tilted) = (plane(0.0, 0.0), plane(0.0, 1e-6));
    let read = |half: f64| {
        let w = ((-half, half), (-half, half));
        unforced(&area(&flat, w), &area(&tilted, w), R)
    };
    assert!(read(0.5e-3).same().is_some());
    assert!(matches!(read(0.05).lie, Lie::Apart { .. }));
}

/// Radii a micron apart: two cylinders, but one place over a patch their
/// difference bends away from by less than the reach.
#[test]
fn two_radii_are_one_place_over_a_small_patch_only() {
    let (r, d) = (0.05, 1e-6);
    let (small, large) = (cylinder(0.0, r), cylinder(-d, r + d));
    let read = |half: f64| {
        let w = ((-half, half), (0.0, 0.01));
        unforced(&area(&small, w), &area(&large, w), R)
    };
    let patch = read(0.1);
    assert!(patch.same().is_some(), "{patch:?}");
    assert_eq!(patch.found, SamePlaceRung::Measured);
    assert!(matches!(read(0.6).lie, Lie::Apart { .. }));
}

#[test]
fn crossing_and_touching_surfaces_are_apart() {
    let (flat, round) = (plane(0.0, 0.0), cylinder(0.0, 0.02));
    let wall = area(&round, ((0.0, std::f64::consts::TAU), (-0.05, 0.05)));
    let read = unforced(&area(&flat, SQUARE), &wall, R);
    assert!(matches!(read.lie, Lie::Apart { .. }), "{read:?}");
    let ball = ball_at(Point3::new(0.0, 0.0, 0.03), 0.03);
    let half_turn = std::f64::consts::PI;
    let whole = ((0.0, std::f64::consts::TAU), (0.0, half_turn));
    let read = unforced(&area(&flat, SQUARE), &area(&ball, whole), R);
    assert!(matches!(read.lie, Lie::Apart { .. }), "{read:?}");
}

/// A quarter of a cylinder as a rational spline, radius 0.05, 0.1 tall, `s`
/// more of its height from `v = 1` up pushed out by `out`.
fn quarter(out: f64) -> NurbsSurface {
    let r = 0.05;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = [(r, 0.0, 1.0), (r, r, w), (0.0, r, 1.0)];
    let heights = [0.0, 0.03, 0.06, 0.1];
    let mut control_points = Vec::new();
    let mut weights = Vec::new();
    for (x, y, weight) in arc {
        for (k, z) in heights.iter().enumerate() {
            let push = if k == 3 { 1.0 + out / r } else { 1.0 };
            control_points.push(Point3::new(x * push, y * push, *z));
            weights.push(weight);
        }
    }
    NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        control_points,
        num_u: 3,
        num_v: 4,
        weights,
    }
}

const ALL: Window = ((0.0, 1.0), (0.0, 3.0));

#[test]
fn a_spline_wall_is_the_cylinder_it_spells_by_a_bound() {
    let spline = SurfaceGeometry::Nurbs(quarter(0.0));
    let round = cylinder(0.0, 0.05);
    let wall = area(&round, ((0.0, FRAC_PI_2), (0.0, 0.1)));
    let read = unforced(&area(&spline, ALL), &wall, R);
    assert_eq!(read.found, SamePlaceRung::Bound);
    assert!(read.same().expect("one place") < 1e-14, "{read:?}");
}

/// The upper third leans out: one place below, apart above.
#[test]
fn a_spline_wall_that_leaves_the_cylinder_is_one_place_in_part() {
    let spline = SurfaceGeometry::Nurbs(quarter(1e-4));
    let round = cylinder(0.0, 0.05);
    let wall = area(&round, ((0.0, FRAC_PI_2), (0.0, 0.1)));
    let read = unforced(&area(&spline, ALL), &wall, R);
    let Lie::OverPart { within, beyond } = read.lie else {
        panic!("{read:?}");
    };
    assert!(within.z < 0.06 && beyond.z > 0.06);
}

/// The same net with its two directions swapped and one of them run
/// backwards is the same place, by a bound.
#[test]
fn two_nets_of_one_surface_are_told_whichever_way_they_run() {
    let one = quarter(0.0);
    let mut other = one.clone();
    (other.degree_u, other.degree_v) = (one.degree_v, one.degree_u);
    (other.num_u, other.num_v) = (one.num_v, one.num_u);
    (other.knots_u, other.knots_v) = (one.knots_v.clone(), one.knots_u.clone());
    for i in 0..other.num_u {
        for j in 0..other.num_v {
            let from = (one.num_u - 1 - j) * one.num_v + i;
            other.control_points[i * other.num_v + j] = one.control_points[from];
            other.weights[i * other.num_v + j] = one.weights[from];
        }
    }
    let (one, other) = (SurfaceGeometry::Nurbs(one), SurfaceGeometry::Nurbs(other));
    let turned = area(&other, ((0.0, 3.0), (0.0, 1.0)));
    let read = unforced(&area(&one, ALL), &turned, R);
    assert_eq!(read.found, SamePlaceRung::Bound);
    assert!(read.same().expect("one place") < 1e-14, "{read:?}");
}

/// Two faces round one edge, and two meeting at a corner, are on each other
/// wherever both reach, and are not one place.
#[test]
fn faces_sharing_an_edge_or_a_corner_are_not_one_place() {
    let floor = plane(0.0, 0.0);
    let square = ((0.0, 0.05), (0.0, 0.05));
    for tilt in [1e-3, 0.3, std::f64::consts::FRAC_PI_2] {
        let wall = plane(0.0, tilt);
        for over in [square, ((0.0, 0.05), (-0.05, 0.0))] {
            // Beside each other round the common edge, then at its end.
            let back = ((-0.05, 0.0), over.1);
            let read = unforced(&area(&floor, back), &area(&wall, square), R);
            assert!(read.same().is_none(), "{tilt} {over:?}: {read:?}");
        }
    }
}

#[test]
fn boxes_apart_share_nothing() {
    let base = plane(0.0, 0.0);
    let read = unforced(
        &area(&base, SQUARE),
        &area(&base, ((0.2, 0.3), (0.0, 0.1))),
        R,
    );
    assert_eq!(read.lie, Lie::NothingShared);
}

/// Each simple kind against itself moved by less and by more than the reach.
#[test]
fn every_simple_kind_is_told_from_its_numbers() {
    let whole = ((0.0, TAU), (0.0, PI));
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = |d: f64| Point3::new(d, 0.0, 0.0);
    let cone = |d| SurfaceGeometry::Cone {
        apex: at(d),
        axis: up,
        half_angle: 0.5,
    };
    let torus = |d| SurfaceGeometry::Torus {
        center: at(d),
        axis: up,
        major_radius: 0.05,
        minor_radius: 0.01,
    };
    let ball = |d| ball_at(at(d), 0.03);
    let kinds: [(Make<'_>, _); 4] = [
        (Box::new(cone), ((0.0, TAU), (0.0, 0.05))),
        (Box::new(torus), ((0.0, TAU), (0.0, TAU))),
        (Box::new(ball), whole),
        (Box::new(|d| cylinder(d, 0.02)), ((0.0, TAU), (0.0, 0.05))),
    ];
    for (make, window) in kinds {
        let (base, near, far) = (make(0.0), make(0.5 * R), make(3.0 * R));
        let read = unforced(&area(&base, window), &area(&near, window), R);
        assert_eq!(read.found, SamePlaceRung::Numbers, "{base:?}");
        assert!(read.same().is_some(), "{read:?}");
        let read = unforced(&area(&base, window), &area(&far, window), R);
        assert!(matches!(read.lie, Lie::Apart { .. }), "{read:?}");
    }
}

/// The rungs of the ladder "same place" in turn: "from the numbers", "from
/// a bound" where the numbers don't serve, "by measuring" where neither
/// does.
#[test]
fn each_way_of_telling_one_place_answers_when_the_ones_before_decline() {
    let flat = plane(0.0, 0.0);
    let read = || surfaces_lie(&area(&flat, SQUARE), &area(&flat, SQUARE), R);
    assert_eq!(read().found, SamePlaceRung::Numbers);
    let read = with_forced_decline(&[("same place", "from the numbers")], read);
    assert_eq!(read.found, SamePlaceRung::Measured);
    let spline = SurfaceGeometry::Nurbs(quarter(0.0));
    let read = || surfaces_lie(&area(&spline, ALL), &area(&spline, ALL), R);
    assert_eq!(read().found, SamePlaceRung::Bound);
    let read = with_forced_decline(&[("same place", "from a bound")], read);
    assert_eq!(read.found, SamePlaceRung::Measured);
    assert!(read.same().is_some());
}

/// A disc across a ball's middle, its rim on the ball, and the half of the
/// ball whose pole is on that rim: they meet in the rim alone. Beside the
/// pole the ball's chart steps along one meridian or not at all, and where
/// the disc holds that meridian they seemed to share an area.
#[test]
fn a_disc_and_a_ball_meeting_through_its_pole_share_no_area() {
    let centre = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(1.0, 0.0, 0.0);
    let ball = SurfaceGeometry::Sphere {
        center: centre,
        axis,
        radius: 0.005,
    };
    // The meridian a pole is read on.
    let pole = Point3::new(0.005, 0.0, 0.0);
    let (u, _) = ball.closest_point(&pole).expect("a foot");
    let out = (ball.point_at(u, 1.0) - centre).cross(&axis);
    let normal = out.normalized().expect("off the pole");
    let disc = SurfaceGeometry::Plane {
        origin: centre,
        normal,
        u_axis: axis,
        v_axis: normal.cross(&axis),
    };
    // No station of the disc's window falls in the box: its rim says it all.
    let mut flat = area(&disc, ((0.03, 0.04), (0.03, 0.04)));
    flat.reach_box = Aabb {
        min: Point3::new(-0.005, -0.005, -0.005),
        max: Point3::new(0.005, 0.005, 0.005),
    };
    flat.boundary = vec![pole];
    let mut round = area(&ball, ((0.0, TAU), (0.0, PI)));
    round.reach_box = Aabb {
        min: Point3::new(0.0049, -0.005, -0.005),
        max: Point3::new(0.005, 0.005, 0.005),
    };
    let placed = unforced(&flat, &round, R);
    assert!(placed.same().is_none(), "{placed:?}");
}
