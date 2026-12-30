//! A curve is on both its surfaces, as nearly as its account says.
//!
//! Every arm that writes a curve down takes it for a special position: axes
//! parallel, square or one. Each is asked here with the second surface off
//! that position by a lean and by a shift, from rounding up to what anyone can
//! see, and the curves it gives are measured. (A plane 2e-5 radians off
//! a cylinder's axis was met in two straight lines 2e-4 off it: corpus YG-X
//! 8234.)

use crate::geometry::curve::CurveEval as _;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use crate::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

type Window = ((f64, f64), (f64, f64));

/// Kinds of surface about `axis` at `at`, with a window of a few units.
fn of_kind(kind: usize, at: Point3, axis: Vec3) -> (SurfaceGeometry, Window) {
    let turn = (0.0, std::f64::consts::TAU);
    let (u_axis, v_axis) = crate::geometry::analytic_surfaces::orthonormal_basis(axis);
    match kind {
        0 => (
            SurfaceGeometry::Plane {
                origin: at,
                normal: axis,
                u_axis,
                v_axis,
            },
            ((-4.0, 4.0), (-4.0, 4.0)),
        ),
        1 => (
            SurfaceGeometry::Cylinder {
                origin: at,
                axis,
                radius: 1.0,
            },
            (turn, (-4.0, 4.0)),
        ),
        2 => (
            SurfaceGeometry::Cone {
                apex: at - axis * 3.0,
                axis,
                half_angle: 0.3,
            },
            (turn, (0.2, 6.0)),
        ),
        3 => (
            SurfaceGeometry::Sphere {
                center: at,
                radius: 1.2,
                axis,
            },
            (turn, (0.0, std::f64::consts::PI)),
        ),
        _ => (
            SurfaceGeometry::Torus {
                center: at,
                axis,
                major_radius: 1.1,
                minor_radius: 0.4,
            },
            (turn, turn),
        ),
    }
}

/// How far `p` stands from `s`.
fn off(s: &SurfaceGeometry, p: &Point3) -> f64 {
    let (u, v) = s.closest_point(p).expect("a nearest point");
    s.point_at(u, v).distance_to(p)
}

#[test]
fn a_curve_is_as_near_its_surfaces_as_it_says() {
    let tolerance = Tolerance::default();
    let small = [0.0, 1e-12, 1e-9, 1e-8, 1e-7, 2e-5, 1e-3];
    let mut wrong = Vec::new();
    for (k1, k2) in (0..5).flat_map(|a| (a..5).map(move |b| (a, b))) {
        let (s1, w1) = of_kind(k1, Point3::new(0.1, -0.2, 0.3), Vec3::new(0.0, 0.0, 1.0));
        for (square, aside, up) in [
            (false, 0.0, 0.0),
            (false, 0.45, 0.2),
            (true, 0.0, 0.0),
            (true, 0.45, 0.2),
        ] {
            // Two rings are marched, the slow way: a few of them.
            let every = if (k1, k2) == (4, 4) { 4 } else { 1 };
            let small = small.iter().step_by(every);
            for (lean, shift) in small.flat_map(|&l| [(l, 0.0), (0.0, l)]) {
                let (s, c) = lean.psin_cos();
                let axis = if square {
                    Vec3::new(0.0, c, s)
                } else {
                    Vec3::new(s, 0.0, c)
                };
                let at = Point3::new(0.1 + aside + shift, -0.2, 0.3 + up);
                let (s2, w2) = of_kind(k2, at, axis);
                let Ok(met) = intersect_surfaces(&s1, w1.0, w1.1, &s2, w2.0, w2.1, &tolerance)
                else {
                    continue;
                };
                for i in &met.intersections {
                    let SurfaceSurfaceIntersection::Curve(curve) = i else {
                        continue;
                    };
                    let (t0, t1) = curve.curve_3d.parameter_range();
                    let worst = (0..=24)
                        .map(|k| curve.curve_3d.point_at(t0 + (t1 - t0) * k as f64 / 24.0))
                        .filter(|p| p.distance_to(&at) < 8.0)
                        .map(|p| off(&s1, &p).max(off(&s2, &p)))
                        .fold(0.0, f64::max);
                    let said = curve.account.certainty;
                    if worst > tolerance.linear_reach().max(1.1 * said.gap()) {
                        wrong.push(format!("{k1}x{k2} square {square} aside {aside} lean {lean:e} shift {shift:e}: {worst:.2e}, said {said:?} {:?}", curve.account.method));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
