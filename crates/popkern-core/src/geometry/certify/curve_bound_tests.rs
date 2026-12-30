use super::*;
use crate::geometry::Vec3;
use crate::geometry::curve_account::CurveMethod;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use crate::tolerance::Tolerance;
use std::f64::consts::TAU;

const ALL_ROUND: (f64, f64) = (0.0, TAU);

fn ring(center: Point3, axis: Vec3, minor_radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Torus {
        center,
        axis,
        major_radius: 1.0,
        minor_radius,
    }
}

fn two_rings() -> (SurfaceGeometry, SurfaceGeometry, Vec<CurveOnSurface>) {
    let a = ring(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.3);
    let b = ring(Point3::new(0.9, 0.1, 0.05), Vec3::new(0.0, 0.6, 0.8), 0.25);
    let found = intersect_surfaces(
        &a,
        ALL_ROUND,
        ALL_ROUND,
        &b,
        ALL_ROUND,
        ALL_ROUND,
        &Tolerance::default(),
    )
    .expect("two rings");
    let curves = found.intersections.into_iter().filter_map(|i| match i {
        SurfaceSurfaceIntersection::Curve(c) => Some(*c),
        SurfaceSurfaceIntersection::CoincidentRegion { .. } => None,
    });
    (a, b, curves.collect())
}

/// The widest gap read at `n` places.
fn read(curve: &CurveOnSurface, a: &SurfaceGeometry, b: &SurfaceGeometry, n: u32) -> f64 {
    use crate::geometry::curve::CurveEval;
    use crate::geometry::surface::SurfaceEval;
    let (t0, t1) = curve.curve_3d.parameter_range();
    (0..=n)
        .map(|k| {
            let t = t0 + (t1 - t0) * f64::from(k) / f64::from(n);
            let p = curve.curve_3d.point_at(t);
            let (q, r) = (curve.curve_uv1.point_at(t), curve.curve_uv2.point_at(t));
            let one = a.point_at(q.x, q.y).distance_to(&p);
            one.max(b.point_at(r.x, r.y).distance_to(&p))
        })
        .fold(0.0, f64::max)
}

/// Recorded failing state: two rings' curves said they were marched, with
/// the widest gap read at one place in each span.
#[test]
fn two_rings_curves_are_proved_to_lie_on_both() {
    let (a, b, curves) = two_rings();
    assert!(!curves.is_empty());
    for c in &curves {
        assert_eq!(c.account.method, CurveMethod::March);
        let bound = bound_curve(c, (&a, &b), Tolerance::default().linear()).expect("proved");
        let seen = read(c, &a, &b, 20_000);
        assert!(seen <= bound, "{seen:e} read past the bound {bound:e}");
        assert!(bound < 10.0 * seen, "{bound:e} for {seen:e}");
    }
}

/// Control: a curve moved off its surfaces in one place between two knots
/// is refused, and the place named.
#[test]
fn a_curve_that_strays_in_one_span_is_refused() {
    let (a, b, mut curves) = two_rings();
    let c = &mut curves[0];
    let k = c.curve_3d.control_points.len() / 3;
    c.curve_3d.control_points[k].z += 1.0e-6;
    let place = c.curve_3d.knots[k + 2] / c.curve_3d.knots[c.curve_3d.knots.len() - 1];
    let told = bound_curve(c, (&a, &b), Tolerance::default().linear());
    let Err(CurveBoundDecline::TooWide { reached, at, .. }) = told else {
        panic!("{told:?}");
    };
    assert!(reached > 1.0e-7 && reached < 1.0e-5, "{reached:e}");
    assert!((at - place).abs() < 0.05, "{at}");
}

/// Asked again a bound comes from memory, the same to the bit; a curve, a
/// surface or a bound not the same is asked anew.
#[test]
fn a_bound_is_remembered_for_the_same_curve_only() {
    use super::super::curve_bound_memo::{answered, bound_curve_once};
    let (a, b, mut curves) = two_rings();
    let c = &mut curves[0];
    let within = Tolerance::default().linear();
    let fresh = bound_curve(c, (&a, &b), within);
    // Already asked by the intersection itself, for half as much.
    let before = answered();
    assert_eq!(bound_curve_once(c, (&a, &b), within), fresh);
    assert_eq!(answered(), before);
    assert_eq!(bound_curve_once(c, (&a, &b), within), fresh);
    assert_eq!(answered(), before + 1);
    let k = c.curve_3d.control_points.len() / 3;
    c.curve_3d.control_points[k].z += 1.0e-6;
    let strayed = bound_curve_once(c, (&a, &b), within);
    assert!(strayed.is_err() && fresh.is_ok(), "{strayed:?}");
    assert_eq!(bound_curve_once(c, (&a, &b), within), strayed);
    assert_eq!(answered(), before + 2);
}
