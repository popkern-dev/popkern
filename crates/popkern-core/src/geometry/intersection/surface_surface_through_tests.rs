use std::f64::consts::TAU;

use super::curve_through;
use crate::geometry::curve::CurveEval;
use crate::geometry::curve_account::EDGE_TO_EDGE;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{Point3, Vec3};

const LINEAR: f64 = 1.0e-8;

fn sphere() -> SurfaceGeometry {
    SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

fn upright(x: f64) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(x, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    }
}

/// Samples of the circle the plane `x` cuts from the unit sphere, at the
/// angles from its top, their charts running on.
fn on_circle(x: f64, angles: impl Iterator<Item = f64>) -> Vec<MarchSample> {
    let r = (1.0 - x * x).sqrt();
    let mut before: Option<f64> = None;
    angles
        .map(|angle| {
            let point = Point3::new(x, r * angle.sin(), r * angle.cos());
            let (u, v1) = project_point_to_uv(&sphere(), &point).expect("on the sphere");
            let u1 = before.map_or(u, |b| u - ((u - b) / TAU).round() * TAU);
            before = Some(u1);
            MarchSample {
                u1,
                v1,
                u2: point.y,
                v2: point.z,
                point,
            }
        })
        .collect()
}

/// The farthest the three curves stand from each other at one parameter.
fn worst(curve: &CurveOnSurface, surfaces: (&SurfaceGeometry, &SurfaceGeometry)) -> f64 {
    (0..=4000)
        .map(|i| {
            let t = f64::from(i) / 4000.0;
            let p = curve.curve_3d.point_at(t);
            let (a, b) = (curve.curve_uv1.point_at(t), curve.curve_uv2.point_at(t));
            let first = surfaces.0.point_at(a.x, a.y).distance_to(&p);
            first.max(surfaces.1.point_at(b.x, b.y).distance_to(&p))
        })
        .fold(0.0, f64::max)
}

/// Past a sphere's pole at a hundredth of its radius the chart sweeps half a
/// turn in a short way. Samples far too sparse for it still give a curve on
/// both surfaces all along: a spline fitted to them stood 0.03 off.
#[test]
fn the_curve_holds_between_sparse_samples() {
    let (ball, wall) = (sphere(), upright(0.01));
    let samples = on_circle(0.01, (-6..=6).map(|i| 0.1 * f64::from(i) + 0.013));
    let curve =
        curve_through((&ball, &wall), &samples, (false, EDGE_TO_EDGE), LINEAR).expect("a curve");
    let off = worst(&curve, (&ball, &wall));
    assert!(off < LINEAR, "{off:e} off");
}

/// Where a chart is singular, at an end, no heading is known: the curve
/// runs on as its neighbours say, and its ends are the samples given.
#[test]
fn an_end_with_no_heading_keeps_its_sample() {
    let (ball, wall) = (sphere(), upright(0.0));
    let mut samples = on_circle(0.0, (0..=40).map(|i| 0.02 * f64::from(i)));
    // The pole's angle is the one the curve leaves it at.
    samples[0].u1 = samples[1].u1;
    let curve =
        curve_through((&ball, &wall), &samples, (false, EDGE_TO_EDGE), LINEAR).expect("a curve");
    assert_eq!(curve.curve_3d.point_at(0.0), samples[0].point);
    let end = curve.curve_3d.point_at(1.0);
    assert!(end.distance_to(&samples[40].point) < 1.0e-15);
    let off = worst(&curve, (&ball, &wall));
    assert!(off < LINEAR, "{off:e} off");
}

/// A trace ending at a pole, its azimuth there named by the last solve a
/// tenth of a turn off and rounding away from the pole's row: the curve
/// arrives on its own meridian. Recorded failing state: its last piece
/// wound round the pole 14,000 times, 1.3e-3 off the ball (BW-V 16148).
#[test]
fn a_curve_ending_at_a_pole_arrives_on_its_meridian() {
    let (ball, wall) = (sphere(), upright(0.0));
    for (off_row, named) in [(0.0, 0.6), (1.0e-16, 0.6), (3.0e-13, 0.6), (2.0e-10, 0.6)] {
        for at_end in [false, true] {
            let mut samples = on_circle(0.0, (0..=20).map(|i| 0.04 * f64::from(i)));
            samples[0].u1 = samples[1].u1 + named;
            samples[0].v1 += off_row * if samples[0].v1 > 1.0 { -1.0 } else { 1.0 };
            if at_end {
                samples.reverse();
            }
            let curve = curve_through((&ball, &wall), &samples, (false, EDGE_TO_EDGE), LINEAR)
                .expect("a curve");
            let off = worst(&curve, (&ball, &wall));
            assert!(off < LINEAR, "{off:e} off, the row missed by {off_row:e}");
        }
    }
}

/// Two equal rods crossing square, one 5e-9 lower: they pass that near to
/// crossing at the top, where the curve turns aside a tenth of a thousandth
/// from it. A trace that ends at the crossing leaves it the way it runs
/// from there on. Recorded failing state: 18 degrees off (FT-V 10116236).
#[test]
fn a_curve_ending_at_a_near_crossing_runs_straight_to_it() {
    let low = 5.0e-9;
    let rod = |axis: Vec3, z: f64| SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, z),
        axis,
        radius: 1.0,
    };
    let along_x = rod(Vec3::new(1.0, 0.0, 0.0), 0.0);
    let along_y = rod(Vec3::new(0.0, 1.0, 0.0), -low);
    let at = |x: f64, y: f64, z: f64| {
        let point = Point3::new(x, y, z);
        let (u1, v1) = project_point_to_uv(&along_x, &point).expect("a foot");
        let (u2, v2) = project_point_to_uv(&along_y, &point).expect("a foot");
        MarchSample {
            u1,
            v1,
            u2,
            v2,
            point,
        }
    };
    let branch = Vec3::new(1.0, 1.0, 0.0).normalized().expect("a branch");
    for apart in [6.0e-4, 8.0e-4, 1.0e-3, 1.5e-3, 2.0e-3, 5.0e-3] {
        let mut samples = vec![at(0.0, 0.0, 1.0)];
        samples.extend((1..=20).map(|i| {
            let y = apart * f64::from(i);
            let x = (y * y - 2.0 * low * (1.0 - y * y).sqrt() - low * low).sqrt();
            at(x, y, (1.0 - y * y).sqrt())
        }));
        let curve = curve_through(
            (&along_x, &along_y),
            &samples,
            (false, EDGE_TO_EDGE),
            LINEAR,
        )
        .expect("a curve");
        let step = curve.curve_3d.point_at(1.0e-6) - curve.curve_3d.point_at(0.0);
        let way = step.normalized().expect("a way");
        assert!(
            way.dot(&branch) > 0.998,
            "{apart} apart leaves along {way:?}"
        );
    }
}
