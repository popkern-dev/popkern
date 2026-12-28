use super::Windows;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

const X: Vec3 = Vec3 {
    x: 1.0,
    y: 0.0,
    z: 0.0,
};
const Y: Vec3 = Vec3 {
    x: 0.0,
    y: 1.0,
    z: 0.0,
};
const Z: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};

fn floor() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Z,
        u_axis: X,
        v_axis: Y,
    }
}

/// A straight curve along a wall comes into the floor's window at 0.501 and
/// leaves the wall's at 0.504, between two samples a tenth apart.
#[test]
fn a_stretch_shorter_than_a_step_is_found() {
    let wall = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: -Y,
        u_axis: X,
        v_axis: Z,
    };
    let floor = floor();
    let windows = Windows {
        surfaces: (&floor, &wall),
        ranges: [(0.501, 2.0), (-1.0, 1.0), (-1.0, 0.504), (-1.0, 1.0)],
        free: [false; 4],
    };
    let samples: Vec<MarchSample> = (0..=10)
        .map(|i| {
            let x = 0.1 * f64::from(i) + 0.05;
            MarchSample {
                u1: x,
                v1: 0.0,
                u2: x,
                v2: 0.0,
                point: Point3::new(x, 0.0, 0.0),
            }
        })
        .collect();
    let kept = windows.with_dips(samples.clone(), &Tolerance::default());
    assert_eq!(kept.len(), samples.len() + 1);
    let inside: Vec<&MarchSample> = kept.iter().filter(|s| !windows.outside(s)).collect();
    assert_eq!(inside.len(), 1);
    assert!((0.501..=0.504).contains(&inside[0].u1), "{}", inside[0].u1);
    // Leaving before it comes in, it is inside nowhere.
    let apart = Windows {
        ranges: [(0.504, 2.0), (-1.0, 1.0), (-1.0, 0.501), (-1.0, 1.0)],
        ..windows
    };
    let kept = apart.with_dips(samples.clone(), &Tolerance::default());
    assert_eq!(kept.len(), samples.len());
}

/// A circle whose top rises `over` the floor window's edge between two
/// samples either side of it: found when it does rise over, and not when it
/// stays short.
#[test]
fn a_dip_between_two_samples_is_found() {
    let count = |over: f64| {
        let post = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, over - 1.0, 0.0),
            axis: Z,
            radius: 1.0,
        };
        let floor = floor();
        let windows = Windows {
            surfaces: (&floor, &post),
            ranges: [
                (-2.0, 2.0),
                (0.0, 1.0),
                (0.0, std::f64::consts::TAU),
                (-1.0, 1.0),
            ],
            free: [false, false, true, false],
        };
        let sample = |across: f64| {
            let height = (1.0 - across * across).sqrt();
            let point = Point3::new(across, over - 1.0 + height, 0.0);
            let (u2, v2) = post.closest_point(&point).expect("on the post");
            MarchSample {
                u1: point.x,
                v1: point.y,
                u2,
                v2,
                point,
            }
        };
        let samples = [-0.35, -0.23, -0.1, 0.12, 0.25, 0.36].map(sample).to_vec();
        let kept = windows.with_dips(samples, &Tolerance::default());
        kept.iter().filter(|s| !windows.outside(s)).count()
    };
    assert_eq!(count(1.0e-3), 1);
    assert_eq!(count(-1.0e-3), 0);
}
