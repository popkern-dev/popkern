use super::*;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// A bicubic patch over [0, 1]², flat in z = 0 with a gentle sag.
fn patch() -> NurbsSurface {
    let n = 4;
    let mut control_points = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let (u, v) = (i as f64 / 3.0, j as f64 / 3.0);
            control_points.push(Point3::new(u, v, 0.1 * u * (1.0 - u) * v));
        }
    }
    NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points,
        num_u: n,
        num_v: n,
        weights: vec![1.0; n * n],
    }
}

fn eval(s: &NurbsSurface, u: f64, v: f64) -> Point3 {
    SurfaceGeometry::Nurbs(s.clone()).point_at(u, v)
}

/// A circular bump of 1e-4 the boundary at v = 0 must follow: no single
/// cubic holds it (the recorded failing state), the conformed patch does
/// within 1e-10, its cross derivative there unchanged.
#[test]
fn a_boundary_follows_a_rational_target_to_the_tolerance() {
    let s = patch();
    let target = |u: f64| {
        let base = eval(&s, u, 0.0);
        let bump = 1e-4 * (std::f64::consts::PI * u).sin().powi(3);
        Point3::new(base.x, base.y - bump, base.z + bump)
    };
    let before = (0..=64)
        .map(|k| k as f64 / 64.0)
        .map(|u| eval(&s, u, 0.0).distance_to(&target(u)))
        .fold(0.0, f64::max);
    assert!(before > 1e-5, "the bump is off the cubic: {before}");
    let conformed = conform_boundary(&s, BoundarySide::VMin, &target, 1e-10).expect("conforms");
    for k in 0..=200 {
        let u = k as f64 / 200.0;
        let miss = eval(&conformed, u, 0.0).distance_to(&target(u));
        assert!(miss <= 1e-10, "u {u}: {miss}");
        // The first cross derivative is kept (finite differences).
        let h = 1e-5;
        let d0 = eval(&s, u, h) - eval(&s, u, 0.0);
        let d1 = eval(&conformed, u, h) - eval(&conformed, u, 0.0);
        assert!((d1 - d0).length() <= 1e-9, "u {u}: cross derivative moved");
    }
    // The far boundary is where it was.
    for k in 0..=20 {
        let u = k as f64 / 20.0;
        assert!(eval(&conformed, u, 1.0).distance_to(&eval(&s, u, 1.0)) < 1e-14);
    }
}

/// Every side: the transposed sides reach their targets too.
#[test]
fn each_side_conforms() {
    let s = patch();
    for side in [
        BoundarySide::UMin,
        BoundarySide::UMax,
        BoundarySide::VMin,
        BoundarySide::VMax,
    ] {
        let on = |t: f64| match side {
            BoundarySide::UMin => (0.0, t),
            BoundarySide::UMax => (1.0, t),
            BoundarySide::VMin => (t, 0.0),
            BoundarySide::VMax => (t, 1.0),
        };
        let target = |t: f64| {
            let (u, v) = on(t);
            let base = eval(&s, u, v);
            Point3::new(
                base.x,
                base.y,
                base.z + 5e-5 * (std::f64::consts::PI * t).sin().powi(3),
            )
        };
        let c = conform_boundary(&s, side, &target, 1e-10).expect("conforms");
        for k in 0..=100 {
            let t = k as f64 / 100.0;
            let (u, v) = on(t);
            assert!(
                eval(&c, u, v).distance_to(&target(t)) <= 1e-10,
                "{side:?} t {t}"
            );
        }
    }
}
