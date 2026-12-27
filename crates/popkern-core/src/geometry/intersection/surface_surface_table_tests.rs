use super::super::super::pair_oracle::{Draw, Window, furthest_from_curves, shared_points};
use super::*;
use crate::attempt::with_forced_decline;
use crate::decision;
use crate::geometry::curve_account::CurveMethod;
use crate::geometry::intersection::surface_surface::intersect_surfaces;
use crate::geometry::{Point3, Vec3};
use std::f64::consts::{PI, TAU};

const ALL_ROUND: (f64, f64) = (0.0, TAU);
const SIMPLE: [SurfaceKind; 5] = [
    SurfaceKind::Plane,
    SurfaceKind::Cylinder,
    SurfaceKind::Cone,
    SurfaceKind::Sphere,
    SurfaceKind::Torus,
];

fn drawn(kind: SurfaceKind, draw: &mut Draw) -> (SurfaceGeometry, Window) {
    let axis = draw.direction();
    let p = draw.point(1.0);
    match kind {
        SurfaceKind::Plane => {
            let (u_axis, v_axis) = crate::geometry::analytic_surfaces::orthonormal_basis(axis);
            let plane = SurfaceGeometry::Plane {
                origin: p,
                normal: axis,
                u_axis,
                v_axis,
            };
            (plane, ((-3.0, 3.0), (-3.0, 3.0)))
        }
        SurfaceKind::Cylinder => {
            let radius = draw.between(0.2, 1.2);
            let rod = SurfaceGeometry::Cylinder {
                origin: p,
                axis,
                radius,
            };
            (rod, (ALL_ROUND, (-3.0, 3.0)))
        }
        SurfaceKind::Cone => {
            let half_angle = draw.between(0.1, 1.2);
            let cone = SurfaceGeometry::Cone {
                apex: p,
                axis,
                half_angle,
            };
            (cone, (ALL_ROUND, (0.05, 2.5)))
        }
        SurfaceKind::Sphere => {
            let radius = draw.between(0.3, 1.5);
            let ball = SurfaceGeometry::Sphere {
                center: p,
                radius,
                axis,
            };
            (ball, (ALL_ROUND, (0.0, PI)))
        }
        SurfaceKind::Torus
        | SurfaceKind::Nurbs
        | SurfaceKind::Gregory
        | SurfaceKind::PolyhedralSpline => {
            let minor_radius = draw.between(0.1, 0.5);
            let ring = SurfaceGeometry::Torus {
                center: p,
                axis,
                major_radius: minor_radius + draw.between(0.1, 1.0),
                minor_radius,
            };
            (ring, (ALL_ROUND, ALL_ROUND))
        }
    }
}

fn solve(
    (a, wa): &(SurfaceGeometry, Window),
    (b, wb): &(SurfaceGeometry, Window),
) -> Vec<SurfaceSurfaceIntersection> {
    let tolerance = Tolerance::default();
    intersect_surfaces(a, wa.0, wa.1, b, wb.0, wb.1, &tolerance)
        .expect("solved")
        .intersections
}

fn methods(found: &[SurfaceSurfaceIntersection]) -> Vec<CurveMethod> {
    let curve = |i: &SurfaceSurfaceIntersection| match i {
        SurfaceSurfaceIntersection::Curve(c) => Some(c.account.method),
        SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
    };
    found.iter().filter_map(curve).collect()
}

/// Recorded failing state: a cone and a cylinder at an angle, two cones, a
/// cone and a ball off its axis, and a ring with anything off its axis were
/// all marched, and nothing said so.
#[test]
fn two_simple_surfaces_anywhere_are_answered_without_a_march() {
    for (i, &first) in SIMPLE.iter().enumerate() {
        for &second in &SIMPLE[i..] {
            let mut draw = Draw::new(97 + i as u64);
            for n in 0..12 {
                let pair = (drawn(first, &mut draw), drawn(second, &mut draw));
                let (found, log) = decision::record(|| solve(&pair.0, &pair.1));
                let marched = methods(&found).contains(&CurveMethod::March);
                let ring_ring = (first, second) == (SurfaceKind::Torus, SurfaceKind::Torus);
                assert!(
                    ring_ring || !marched,
                    "{first:?} {second:?} {n}: {:?}",
                    log.rendered()
                );
                let mut points = shared_points((&pair.0.0, pair.0.1), (&pair.1.0, pair.1.1), 12);
                points.extend(shared_points(
                    (&pair.1.0, pair.1.1),
                    (&pair.0.0, pair.0.1),
                    12,
                ));
                let off = furthest_from_curves(&points, &found);
                assert!(off < 1e-7, "{first:?} {second:?} {n}: {off:e} off");
            }
        }
    }
}

type Forced = &'static [(&'static str, &'static str)];

/// The march is the last way of each pair, and says what sent it there.
#[test]
fn a_pair_whose_ways_all_decline_is_marched_with_the_reasons() {
    let (rod, cone, ring) = (rod(), leaning_cone(), leaning_ring());
    let lines: Forced = &[("surface pair", "swept lines")];
    let circles: Forced = &[("surface pair", "swept circles")];
    for (other, forced) in [(&cone, lines), (&ring, circles)] {
        let swept = methods(&solve(&rod, other));
        assert!(!swept.is_empty() && swept.iter().all(|m| *m == CurveMethod::SweptRoots));
        let (found, log) = decision::record(|| with_forced_decline(forced, || solve(&rod, other)));
        assert!(methods(&found).contains(&CurveMethod::March), "{forced:?}");
        let line = log.rendered().join("\n");
        assert!(line.contains("march served"), "{line}");
    }
}

/// Every way is on the climb of a pair whose entry has it, and with it
/// turned off the next one answers.
#[test]
fn each_way_hands_on_to_the_next() {
    let plane = (
        SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 0.1),
            normal: Vec3::new(0.0, 0.0, 1.0),
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: Vec3::new(0.0, 1.0, 0.0),
        },
        ((-3.0, 3.0), (-3.0, 3.0)),
    );
    let ball = (
        SurfaceGeometry::Sphere {
            center: Point3::new(0.2, 0.0, 0.0),
            radius: 0.6,
            axis: Vec3::new(0.0, 0.0, 1.0),
        },
        (ALL_ROUND, (0.0, PI)),
    );
    let net = |s: &(SurfaceGeometry, Window)| {
        let nurbs = s.0.to_nurbs_in_range(s.1.0, s.1.1);
        (SurfaceGeometry::Nurbs(nurbs), s.1)
    };
    let (rod, cone, ring) = (rod(), leaning_cone(), leaning_ring());
    let scenes: [(Forced, _, _); 9] = [
        (&[("surface pair", "plane section")], &plane, &ball),
        (&[("surface pair", "rulings of two cylinders")], &rod, &rod),
        (&[("surface pair", "circles about one axis")], &rod, &cone),
        (&[("surface pair", "lines through one tip")], &cone, &cone),
        (
            &[
                ("surface pair", "rows of a control net"),
                ("surface pair", "circles about one axis"),
            ],
            &plane,
            &net(&rod),
        ),
        (
            &[("surface pair", "level curve about an axis")],
            &rod,
            &net(&ball),
        ),
        (&[("surface pair", "one place")], &rod, &cone),
        (&[("surface pair", "swept lines")], &rod, &cone),
        (&[("surface pair", "swept circles")], &ball, &ring),
    ];
    for (forced, a, b) in scenes {
        let (_, log) = decision::record(|| with_forced_decline(forced, || solve(a, b)));
        let line = log.rendered().join("\n");
        assert!(
            line.contains(&format!("{} declined", forced[0].1)),
            "{line}"
        );
        assert!(line.contains(" served"), "{line}");
    }
}

fn rod() -> (SurfaceGeometry, Window) {
    let rod = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 0.4,
    };
    (rod, (ALL_ROUND, (-3.0, 3.0)))
}

fn leaning_cone() -> (SurfaceGeometry, Window) {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(-1.5, 0.1, 0.0),
        axis: Vec3::new(0.96, 0.0, 0.28),
        half_angle: 0.5,
    };
    (cone, (ALL_ROUND, (0.05, 3.0)))
}

fn leaning_ring() -> (SurfaceGeometry, Window) {
    let ring = SurfaceGeometry::Torus {
        center: Point3::new(0.0, 0.1, 0.0),
        axis: Vec3::new(0.28, 0.96, 0.0),
        major_radius: 1.0,
        minor_radius: 0.3,
    };
    (ring, (ALL_ROUND, ALL_ROUND))
}

/// Two rings are marched, and every curve of theirs is proved to lie on
/// both.
#[test]
fn two_rings_anywhere_are_followed_and_proved() {
    use crate::geometry::curve_account::CurveCertainty;
    let mut draw = Draw::new(23);
    let mut curves = 0;
    for n in 0..20 {
        let ring = |draw: &mut Draw| drawn(SurfaceKind::Torus, draw);
        for i in solve(&ring(&mut draw), &ring(&mut draw)) {
            let SurfaceSurfaceIntersection::Curve(c) = i else {
                panic!("{n}: one place");
            };
            let CurveCertainty::Certified { within } = c.account.certainty else {
                panic!("{n}: {:?}", c.account);
            };
            assert!(within <= Tolerance::default().linear(), "{n}: {within:e}");
            curves += 1;
        }
    }
    assert!(curves > 10, "{curves}");
}

/// Two cones about one axis, tips apart: a circle past both tips and one
/// between them.
#[test]
fn cones_about_one_axis_meet_in_exact_circles() {
    let cone = |z: f64, up: f64, half_angle: f64| SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, z),
        axis: Vec3::new(0.0, 0.0, up),
        half_angle,
    };
    let rows = (ALL_ROUND, (0.0, 5.0));
    for (a, b, radius) in [
        (cone(0.0, 1.0, 0.5), cone(1.0, 1.0, 0.8), None),
        (cone(1.0, 1.0, 0.8), cone(0.0, 1.0, 0.5), None),
        (
            cone(0.0, 1.0, 0.5),
            cone(2.0, -1.0, 0.5),
            Some(0.5_f64.tan()),
        ),
    ] {
        let found = solve(&(a.clone(), rows), &(b.clone(), rows));
        assert_eq!(methods(&found), [CurveMethod::Conic]);
        let points = shared_points((&a, rows), (&b, rows), 12);
        assert!(furthest_from_curves(&points, &found) < 1e-9);
        if let (Some(r), Some(p)) = (radius, points.first()) {
            assert!((p.x.hypot(p.y) - r).abs() < 1e-9);
        }
    }
}
