//! Every closed-form pair at 0.1 mm, 10 mm and a metre, up to three
//! tolerances either side of a touch. How the two meet
//! is a matter of distance, so the size must not matter.

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use super::surface_surface::{SurfaceSurfaceIntersection, intersect_surfaces};
use super::{CurveIntersection, intersect_curves};
use crate::geometry::curve::CurveGeometry;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

const SIZES: [f64; 3] = [1e-4, 1e-2, 1.0];
/// How far one goes into the other, and whether it touches, crosses or
/// passes clear.
const DEPTHS: [(f64, Meeting); 5] = [
    (3e-8, Meeting::Crosses),
    (0.5e-8, Meeting::Touches),
    (0.0, Meeting::Touches),
    (-0.5e-8, Meeting::Touches),
    (-3e-8, Meeting::Misses),
];

#[derive(Debug, Clone, Copy, PartialEq)]
enum Meeting {
    Crosses,
    Touches,
    Misses,
}

fn at(x: f64, z: f64) -> Point3 {
    Point3::new(x, 0.0, z)
}

fn cylinder(x: f64, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: at(x, 0.0),
        axis: Vec3::Z,
        radius,
    }
}

fn sphere(center: Point3, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center,
        radius,
        axis: Vec3::Z,
    }
}

fn cone(z: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cone {
        apex: at(0.0, z),
        axis: Vec3::Z,
        half_angle: FRAC_PI_4,
    }
}

fn torus(z: f64, major_radius: f64, minor_radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Torus {
        center: at(0.0, z),
        axis: Vec3::Z,
        major_radius,
        minor_radius,
    }
}

fn level(z: f64) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: at(0.0, z),
        normal: Vec3::Z,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// The pair of a family at a size, one a depth into the other.
type Pair = fn(f64, f64) -> [SurfaceGeometry; 2];

#[test]
fn surfaces_meet_by_distance_at_every_size() {
    let families: [(&str, usize, Pair); 9] = [
        ("cylinder in a sphere", 2, |r, d| {
            [cylinder(0.0, r), sphere(at(0.0, 0.0), r + d)]
        }),
        ("cylinder beside a cylinder", 2, |r, d| {
            [cylinder(0.0, r), cylinder(1.7 * r - d, 0.7 * r)]
        }),
        ("sphere beside a sphere", 1, |r, d| {
            [
                sphere(at(0.0, 0.0), r),
                sphere(at(0.0, 1.7 * r - d), 0.7 * r),
            ]
        }),
        ("plane on a sphere", 1, |r, d| {
            [level(r - d), sphere(at(0.0, 0.0), r)]
        }),
        // The ruling passes r - d from the centre.
        ("sphere in a cone", 2, |r, d| {
            [cone(0.0), sphere(at(0.0, 2f64.sqrt() * (r - d)), r)]
        }),
        ("cylinder round a torus", 2, |r, d| {
            [cylinder(0.0, 1.3 * r - d), torus(0.0, r, 0.3 * r)]
        }),
        ("cone round a torus", 2, |r, d| {
            // Its ruling passes 0.3 r - d from the tube's middle.
            [
                cone(2f64.sqrt() * (0.3 * r - d) - r),
                torus(0.0, r, 0.3 * r),
            ]
        }),
        ("torus on a torus", 2, |r, d| {
            [torus(0.0, r, 0.3 * r), torus(0.5 * r - d, r, 0.2 * r)]
        }),
        ("plane on a torus", 2, |r, d| {
            [level(0.3 * r - d), torus(0.0, r, 0.3 * r)]
        }),
    ];
    let tolerance = Tolerance::default();
    for (family, curves, pair) in families {
        for size in SIZES {
            for (depth, meeting) in DEPTHS {
                let pair = pair(size, depth);
                let window = |s: &SurfaceGeometry| match s {
                    SurfaceGeometry::Sphere { .. } => ((0.0, TAU), (0.0, PI)),
                    SurfaceGeometry::Torus { .. } => ((0.0, TAU), (0.0, TAU)),
                    SurfaceGeometry::Plane { .. } => ((-size, size), (-size, size)),
                    _ => ((0.0, TAU), (-4.0 * size, 4.0 * size)),
                };
                let ((u1, v1), (u2, v2)) = (window(&pair[0]), window(&pair[1]));
                let met = intersect_surfaces(&pair[0], u1, v1, &pair[1], u2, v2, &tolerance)
                    .expect("solved")
                    .intersections;
                let found = met
                    .iter()
                    .filter(|m| matches!(m, SurfaceSurfaceIntersection::Curve(_)))
                    .count();
                // A touch is no curve: contact discovery reports it.
                let expected = if meeting == Meeting::Crosses {
                    curves
                } else {
                    0
                };
                assert_eq!(found, expected, "{family}, {size} m, {depth:e} deep");
            }
        }
    }
}

#[test]
fn curves_meet_by_distance_at_every_size() {
    let tolerance = Tolerance::default();
    let circle = |center: Point3, normal: Vec3, radius: f64| CurveGeometry::Circle {
        center,
        normal,
        radius,
    };
    let whole = (0.0, TAU);
    for r in SIZES {
        let here = circle(at(0.0, 0.0), Vec3::Z, r);
        for (depth, meeting) in DEPTHS {
            let line = CurveGeometry::Line {
                origin: Point3::new(-3.0 * r, r - depth, 0.0),
                direction: Vec3::new(1.0, 0.0, 0.0),
            };
            let beside = circle(at(1.7 * r - depth, 0.0), Vec3::Z, 0.7 * r);
            let inside = circle(at(0.3 * r + depth, 0.0), Vec3::Z, 0.7 * r);
            // Upright, across the first one's plane along the line it
            // crosses at two places as far apart as the first one is wide.
            let upright = circle(
                Point3::new(0.0, r - depth, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                2f64.sqrt() * (depth.abs() * r).sqrt(),
            );
            let families = [
                ("line", &line, (0.0, 6.0 * r)),
                ("circle beside", &beside, whole),
                ("circle inside", &inside, whole),
            ];
            for (family, other, range) in families {
                let met = intersect_curves(&here, whole, other, range, &tolerance)
                    .expect("solved")
                    .intersections;
                let expected = match meeting {
                    Meeting::Crosses => 2,
                    Meeting::Touches => 1,
                    Meeting::Misses => 0,
                };
                assert_eq!(met.len(), expected, "{family}, {r} m, {depth:e} deep");
                for m in &met {
                    let CurveIntersection::Point { point, .. } = m else {
                        panic!("{family}: circles that touch do not lie together");
                    };
                    let off = ((*point - at(0.0, 0.0)).length() - r).abs();
                    assert!(off <= tolerance.linear(), "{family}, {r} m: {off:e} off");
                }
            }
            if meeting == Meeting::Crosses {
                let met = intersect_curves(&here, whole, &upright, whole, &tolerance)
                    .expect("solved")
                    .intersections;
                assert_eq!(met.len(), 2, "circle upright, {r} m");
            }
        }
    }
}
