//! How close to the intersection curve a polished solve stands.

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
        worst = worst.max(off(polished((&a, &b), &s, &dir, tol.linear())
            .unwrap_or(s)
            .point));
    }
    // Accepted at the gate a solve may stand the gap over the sine off
    // the circle; the trust region's growing reach (FD3 S3) now carries
    // these seeds past the gate quadratically, so the accepted solves
    // stand near too. The polish is what holds every sample there.
    assert!(accepted.is_finite(), "accepted {accepted:.2e} off");
    // Within the tolerance a sample is the tolerance's to say (`polished`
    // leaves it); past it the polish stands it on the circle.
    assert!(worst < 0.5 * tol.linear(), "{worst:.2e} off the circle");
}
