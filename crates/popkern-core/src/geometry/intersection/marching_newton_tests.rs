//! How close to the intersection curve a polished solve stands.

use super::super::marching_settle::settled;
use super::*;

/// Two unit balls meeting at a shallow angle: a solve accepted where the
/// surfaces came within the tolerance of each other can stand that gap
/// over the sine of their angle off their circle (here 20 times), and a
/// record through such points passes beside the vertices lying on it;
/// polished, it stands on the circle to far within the tolerance. Seeds a
/// hundredth off, 20 iterations: the march's trust region converges.
#[test]
fn a_polished_solve_stands_on_the_curve_not_within_its_gap() {
    let tol = Tolerance::default();
    // Centres 2h apart on x: the circle lies in x = h, radius √(1 − h²),
    // the surfaces crossing there at twice asin(h).
    let h = 0.025;
    let ball = |x: f64| SurfaceGeometry::Sphere {
        center: Point3::new(x, 0.0, 0.0),
        radius: 1.0,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let (a, b) = (ball(0.0), ball(2.0 * h));
    let r = (1.0 - h * h).sqrt();
    let (mut accepted, mut worst) = (0.0_f64, 0.0_f64);
    for k in 0..40 {
        // Off the pole, whose chart is singular.
        let angle = 0.3 + 0.03 * f64::from(k);
        let on = Point3::new(h, r * angle.sin(), r * angle.cos());
        let dir = Vec3::new(0.0, angle.cos(), -angle.sin());
        // Seeds off the curve by a hundredth, across it.
        let seed = Point3::new(h + 1e-2, on.y, on.z);
        let (ua, ub) = (
            a.closest_point(&seed).unwrap(),
            b.closest_point(&seed).unwrap(),
        );
        let (s, _) =
            march_project_with_iters(&a, ua.0, ua.1, &b, ub.0, ub.1, &on, &dir, &tol).unwrap();
        let off = |p: Point3| (p.x - h).hypot(p.y.hypot(p.z) - r);
        accepted = accepted.max(off(s.point));
        worst = worst.max(off(settled((&a, &b), s, &dir, tol.linear()).point));
    }
    // Accepted at the gate a solve may stand the gap over the sine off
    // the circle; the trust region's growing reach (FD3 S3) now carries
    // these seeds past the gate quadratically, so the accepted solves
    // stand near too. The polish is what holds every sample there.
    assert!(accepted.is_finite(), "accepted {accepted:.2e} off");
    assert!(worst < 1e-2 * tol.linear(), "{worst:.2e} off the circle");
}

/// Two balls crossing at a sine of 2e-4 in a small circle that passes
/// 1.5e-3 from the first one's pole. A sample 3e-6 off it, the surfaces 6e-10
/// apart there, settles on the circle: the first step turns the chart and
/// parts them by more than that. Stopped at it, the sample stayed where it
/// was. So do those four times as far from the pole and from the circle, where
/// the pole is too far for the solve in space (BG-V 17776).
#[test]
fn a_sample_beside_a_pole_settles_through_a_step_that_parts_them() {
    settles_on_a_circle_past_a_pole(0.01, 0.15, 3e-6);
    settles_on_a_circle_past_a_pole(0.02, 0.30, 1.2e-5);
    settles_on_a_circle_past_a_pole(0.02, 0.60, 2.0e-5);
}

/// A circle `small` round (an angle) through the first ball's pole, looked at
/// `past` further round it from there, the sample `off` it.
fn settles_on_a_circle_past_a_pole(small: f64, past: f64, off: f64) {
    use crate::geometry::uv_projection::project_point_to_uv;
    let ball = |along: f64, radius: f64, axis: Vec3| {
        let (x, z) = (small.sin(), small.cos());
        SurfaceGeometry::Sphere {
            center: Point3::new(x * along, 0.0, z * along),
            radius,
            axis,
        }
    };
    let wide = 1.02_f64;
    let apart = small.cos() - (wide * wide - small.sin().powi(2)).sqrt();
    // The second's own poles are far off, so its chart hides no turn.
    let first = ball(0.0, 1.0, Vec3::new(0.0, 0.0, 1.0));
    let second = ball(apart, wide, Vec3::new(1.0, 0.0, 0.0));
    // A place at `reach` from the circle's middle, as an angle round it.
    let place = |reach: f64, turn: f64| {
        let out = Vec3::new(small.cos(), 0.0, -small.sin()) * turn.cos()
            + Vec3::new(0.0, 1.0, 0.0) * turn.sin();
        let axis = Vec3::new(small.sin(), 0.0, small.cos());
        Point3::new(0.0, 0.0, 0.0) + axis * reach.cos() + out * reach.sin()
    };
    let turn = std::f64::consts::PI + past;
    let along = (place(small, turn + 1e-4) - place(small, turn - 1e-4))
        .normalized()
        .expect("a way");
    let start = place(small + off, turn);
    let (u1, v1) = project_point_to_uv(&first, &start).expect("a foot");
    let (u2, v2) = project_point_to_uv(&second, &start).expect("a foot");
    let sample = MarchSample {
        u1,
        v1,
        u2,
        v2,
        point: start,
    };
    let on = settled((&first, &second), sample, &along, 1e-8).point;
    let off = (on.distance_to(&place(small, turn))).abs();
    assert!(off < 1e-9, "{past}: {off:e} from the circle");
}
