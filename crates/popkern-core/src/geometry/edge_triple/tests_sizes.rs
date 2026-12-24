//! The edges two round surfaces share, at 0.1 mm, 10 mm and a metre. A
//! check that compared an area with the tolerance declined every sphere of
//! 0.1 mm and less.

use std::f64::consts::FRAC_PI_4;

use super::tests_support::assert_guarantees;
use crate::geometry::edge_triple::{
    AnalyticPair, EdgeAnchors, EdgeTripleOptions, EdgeTripleProvenance, compute_edge_geometry,
};
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

const SIZES: [f64; 3] = [1e-4, 1e-2, 1.0];

fn at(x: f64, z: f64) -> Point3 {
    Point3::new(x, 0.0, z)
}

fn sphere(center: Point3, radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center,
        radius,
        axis: Vec3::Z,
    }
}

fn cylinder(radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: at(0.0, 0.0),
        axis: Vec3::Z,
        radius,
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

fn cone() -> SurfaceGeometry {
    SurfaceGeometry::Cone {
        apex: at(0.0, 0.0),
        axis: Vec3::Z,
        half_angle: FRAC_PI_4,
    }
}

/// A quarter turn about the axis from a place on the circle of `radius`
/// at height `z`.
fn quarter(radius: f64, z: f64) -> (Point3, Point3) {
    (at(radius, z), Point3::new(0.0, radius, z))
}

/// The closed form that served the edge between `ends`, checked against
/// both surfaces.
fn served(pair: &[SurfaceGeometry; 2], (start, end): (Point3, Point3)) -> Option<AnalyticPair> {
    let tolerance = Tolerance::default();
    let options = EdgeTripleOptions::default();
    let anchors = EdgeAnchors::Open { start, end };
    let edge =
        compute_edge_geometry(&pair[0], &pair[1], anchors, None, &tolerance, &options).ok()?;
    let EdgeTripleProvenance::AnalyticIntersection { kind, .. } = edge.provenance else {
        return None;
    };
    assert_guarantees(&edge, &pair[0], &pair[1], start, end, &tolerance);
    Some(kind)
}

#[test]
fn a_circle_two_round_surfaces_share_is_exact_at_every_size() {
    for r in SIZES {
        // Three tolerances deep, and well in.
        for depth in [3e-8, 0.1 * r] {
            let half = (depth * (2.0 * r - depth)).sqrt();
            // A ruling passes r - depth from the ball's centre.
            let up = 2f64.sqrt() * (r - depth);
            let along = 0.5 * 2f64.sqrt() * (r - depth + half);
            let in_cone = [sphere(at(0.0, up), r), cone()];
            let met = served(&in_cone, quarter(along, along));
            assert_eq!(met, Some(AnalyticPair::SphereCone), "{r} {depth:e}");

            let in_ball = [cylinder(r - depth), sphere(at(0.0, 0.0), r)];
            let met = served(&in_ball, quarter(r - depth, half));
            assert_eq!(met, Some(AnalyticPair::CylinderSphere), "{r} {depth:e}");

            // A tube of radius r round 3 r.
            let round_tube = [cylinder(4.0 * r - depth), torus(0.0, 3.0 * r, r)];
            let met = served(&round_tube, quarter(4.0 * r - depth, half));
            assert_eq!(met, Some(AnalyticPair::CylinderTorus), "{r} {depth:e}");

            // Two such tubes, one above the other.
            let apart = 2.0 * (r - depth);
            let tubes = [torus(0.0, 3.0 * r, r), torus(apart, 3.0 * r, r)];
            let met = served(&tubes, quarter(3.0 * r + half, 0.5 * apart));
            assert_eq!(met, Some(AnalyticPair::TorusTorus), "{r} {depth:e}");
        }
    }
}

#[test]
fn a_touch_is_an_edge_on_both_or_none_and_a_miss_is_none() {
    for r in SIZES {
        // An edge asked for along a touch may be had (a tangent edge is
        // one), and `served` holds it to both surfaces.
        for (depth, touches) in [(0.5e-8, true), (0.0, true), (-3e-8, false)] {
            let up = 2f64.sqrt() * (r - depth);
            let on_cone = [sphere(at(0.0, up), r), cone()];
            let in_cone = served(&on_cone, quarter(0.5 * up, 0.5 * up));
            let on_ball = [cylinder(r - depth), sphere(at(0.0, 0.0), r)];
            let in_ball = served(&on_ball, quarter(r - depth, 0.0));
            assert!(touches || in_cone.is_none(), "{r} {depth:e}");
            assert!(touches || in_ball.is_none(), "{r} {depth:e}");
        }
    }
}

#[test]
fn a_curve_off_the_cones_axis_is_exact_at_every_size() {
    // A round of radius r whose middle stands 0.8 r off the cone's axis.
    let slant = 0.5_f64.sqrt();
    for r in SIZES {
        for (is_ball, kind) in [
            (true, AnalyticPair::SphereCone),
            (false, AnalyticPair::CylinderCone),
        ] {
            let middle = at(0.8 * r, 1.6 * r);
            let other = if is_ball {
                sphere(middle, r)
            } else {
                SurfaceGeometry::Cylinder {
                    origin: middle,
                    axis: Vec3::Z,
                    radius: r,
                }
            };
            // Where the cone's ruling at `u` leaves it.
            let far = |u: f64| {
                let ruling = Vec3::new(u.cos() * slant, u.sin() * slant, slant);
                let from = at(0.0, 0.0) - middle;
                let line = if is_ball {
                    crate::geometry::line_past_round::LinePastRound::centre(from, ruling)
                } else {
                    crate::geometry::line_past_round::LinePastRound::axis(from, ruling, Vec3::Z)
                };
                let [_, out] = line.unwrap().crossings(r).unwrap();
                at(0.0, 0.0) + ruling * out
            };
            let ends = (far(0.1), far(0.5));
            assert_eq!(served(&[other, cone()], ends), Some(kind), "{r} {is_ball}");
        }
    }
}
