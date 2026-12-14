//! Every arm that meets in a circle hands over pcurves that run with
//! their 3D curve: one parameter is one point of all three. Trims clip
//! in the charts and place the piece on the 3D curve by its parameter,
//! so a pcurve at its own speed puts a partial arc's ends off its flats
//! (PK-1414: a cross-shaped recess in a ball, 0.027 off).

use super::surface_surface::{SurfaceSurfaceIntersection, intersect_surfaces};
use crate::geometry::curve::CurveEval;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, PortableMath, Vec3};
use crate::tolerance::Tolerance;

const Z: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};

/// Largest gap between a record's 3D point and either pcurve's point at
/// the same parameter, over stations away from the circle's eighths.
fn worst_gap(s1: &SurfaceGeometry, s2: &SurfaceGeometry) -> (usize, f64) {
    let window = |s: &SurfaceGeometry| match s {
        SurfaceGeometry::Plane { .. } => ((-30.0, 30.0), (-30.0, 30.0)),
        SurfaceGeometry::Sphere { .. } => {
            ((0.0, std::f64::consts::TAU), (0.0, std::f64::consts::PI))
        }
        _ => ((0.0, std::f64::consts::TAU), (0.5, 30.0)),
    };
    let ((u1, v1), (u2, v2)) = (window(s1), window(s2));
    let found =
        intersect_surfaces(s1, u1, v1, s2, u2, v2, &Tolerance::default()).expect("intersects");
    let mut worst = 0.0_f64;
    let mut curves = 0;
    for f in &found.intersections {
        let SurfaceSurfaceIntersection::Curve(c) = f else {
            continue;
        };
        curves += 1;
        let (t0, t1) = c.curve_3d.parameter_range();
        for k in 0..97 {
            let t = t0 + (t1 - t0) * (f64::from(k) + 0.37) / 97.0;
            let p = c.curve_3d.point_at(t);
            for (s, uv) in [(s1, &c.curve_uv1), (s2, &c.curve_uv2)] {
                let q = uv.point_at(t);
                worst = worst.max(s.point_at(q.x, q.y).distance_to(&p));
            }
        }
    }
    (curves, worst)
}

#[test]
fn coaxial_circle_records_run_with_their_pcurves() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let cylinder = SurfaceGeometry::Cylinder {
        origin: o,
        axis: Z,
        radius: 2.0,
    };
    let cone = SurfaceGeometry::Cone {
        apex: o,
        axis: Z,
        half_angle: 0.4,
    };
    let ball = |axis: Vec3| SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 12.0),
        radius: 9.0,
        axis,
    };
    let tilted = Vec3::new(0.48, 0.6, 0.64);
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 12.0),
        normal: Z,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let pairs = [
        ("cylinder x ball at its pole", &cylinder, &ball(Z)),
        ("cylinder x ball", &cylinder, &ball(tilted)),
        ("cone x ball at its pole", &cone, &ball(Z)),
        ("cone x ball", &cone, &ball(tilted)),
        ("cylinder x cone", &cylinder, &cone),
        ("plane x cylinder", &plane, &cylinder),
        ("plane x cone", &plane, &cone),
        ("plane x ball", &plane, &ball(tilted)),
    ];
    let mut off = Vec::new();
    for (name, a, b) in pairs {
        for (order, s1, s2) in [("", a, b), (" swapped", b, a)] {
            let (curves, worst) = worst_gap(s1, s2);
            assert!(curves > 0, "{name}{order}: no circle");
            if worst > 1e-5 {
                off.push(format!("{name}{order}: {worst:.2e}"));
            }
        }
    }
    assert!(off.is_empty(), "records off their pcurves: {off:#?}");
}

/// A marched loop once round a cylinder, off a free-form surface with no
/// period of its own, runs its chart continuously from the seam to the
/// seam. Its samples wrap where they cross the seam; fitted as they were,
/// the pcurve swept the chart back in one step, and the sweep read as
/// crossings of every wall it passed: a Torx recess in a free-form face
/// declined at every angle (PK-1414).
#[test]
fn a_loop_round_a_cylinder_off_a_free_form_surface_has_no_jump() {
    let n = 6;
    let wavy = crate::geometry::nurbs_surface::NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        num_u: n,
        num_v: n,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
        control_points: (0..n * n)
            .map(|k| {
                let (i, j) = ((k / n) as f64, (k % n) as f64);
                let lift = 3.0 * (i * 1.1 + 0.3).psin() * (j * 0.9).pcos();
                Point3::new(i * 10.0 - 25.0, j * 10.0 - 25.0, lift)
            })
            .collect(),
        weights: vec![1.0; n * n],
    };
    let sheet = SurfaceGeometry::Nurbs(wavy);
    let rod = SurfaceGeometry::Cylinder {
        origin: Point3::new(1.0, -2.0, -10.0),
        axis: Vec3::new(0.06, -0.03, 1.0),
        radius: 1.5,
    };
    let tol = Tolerance::default();
    let turn = (0.0, std::f64::consts::TAU);
    for swapped in [false, true] {
        let found = if swapped {
            intersect_surfaces(
                &rod,
                turn,
                (0.0, 20.0),
                &sheet,
                (0.0, 3.0),
                (0.0, 3.0),
                &tol,
            )
        } else {
            intersect_surfaces(
                &sheet,
                (0.0, 3.0),
                (0.0, 3.0),
                &rod,
                turn,
                (0.0, 20.0),
                &tol,
            )
        }
        .expect("intersects");
        let mut swept = 0.0;
        for f in &found.intersections {
            let SurfaceSurfaceIntersection::Curve(c) = f else {
                continue;
            };
            let on_rod = if swapped { &c.curve_uv1 } else { &c.curve_uv2 };
            let (t0, t1) = on_rod.parameter_range();
            let at = |k: i32| on_rod.point_at(t0 + (t1 - t0) * f64::from(k) / 2000.0).x;
            for k in 0..2000 {
                let step = (at(k + 1) - at(k)).abs();
                assert!(step < 0.05, "the chart jumps {step} at {k} of 2000");
                swept += step;
            }
        }
        assert!(
            (swept - std::f64::consts::TAU).abs() < 1e-3,
            "swept {swept}"
        );
    }
}
