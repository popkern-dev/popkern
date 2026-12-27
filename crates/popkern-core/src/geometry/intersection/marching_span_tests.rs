use super::super::march;
use super::*;
use crate::geometry::intersection::degeneracy::DefaultDegeneracyHandler;
use crate::tolerance::Tolerance;
use std::f64::consts::TAU;

fn cylinder(radius: f64) -> SurfaceGeometry {
    SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius,
    }
}

fn level(z: f64) -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, z),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// The sample of the circle where `cylinder(r)` meets `level(z)` at `angle`.
fn on_circle(r: f64, z: f64, angle: f64) -> MarchSample {
    let (x, y) = (r * angle.cos(), r * angle.sin());
    MarchSample {
        u1: angle,
        v1: z,
        u2: x,
        v2: y,
        point: Point3::new(x, y, z),
    }
}

/// A circle of 1 m radius, marched: a few hundred samples, closed on its
/// start, and the cubic through them on the circle to the tolerance
/// between them too. Stepping so that the chords held took 62,000.
#[test]
fn a_metre_circle_takes_hundreds_of_samples() {
    let tol = Tolerance::default();
    let (tube, floor) = (cylinder(1.0), level(0.5));
    let start = on_circle(1.0, 0.5, 0.3);
    let (samples, closed) = march(
        &tube,
        (0.0, TAU),
        (-1.0, 1.0),
        &floor,
        (-2.0, 2.0),
        (-2.0, 2.0),
        &start,
        &tol,
        &DefaultDegeneracyHandler,
    );
    assert!(closed);
    assert!(
        (100..1000).contains(&samples.len()),
        "{} samples",
        samples.len()
    );
    assert_eq!(samples[samples.len() - 1].point, start.point);
    let mut fitted = Vec::new();
    crate::geometry::intersection::surface_surface::fit_marched_trace(
        &samples,
        crate::geometry::intersection::surface_surface::Followed {
            is_closed: closed,
            ends: crate::geometry::curve_account::CLOSED_ENDS,
        },
        (&tube, &floor),
        &tol,
        &mut fitted,
    )
    .expect("a curve");
    let mut worst = 0.0_f64;
    for record in &fitted {
        let crate::geometry::intersection::SurfaceSurfaceIntersection::Curve(c) = record else {
            panic!("a curve");
        };
        for k in 0..=5000 {
            use crate::geometry::curve::CurveEval;
            let t = k as f64 / 5000.0;
            let p = c.curve_3d.point_at(t);
            let uv = c.curve_uv1.point_at(t);
            worst = worst
                .max((p.x.hypot(p.y) - 1.0).abs())
                .max((p.z - 0.5).abs())
                .max(tube.point_at(uv.x, uv.y).distance_to(&p));
        }
    }
    assert!(
        !fitted.is_empty() && worst <= tol.linear(),
        "strays {worst:.2e}"
    );
}

/// The measured straying is the cubic's own: an arc of a circle's error is
/// known, `h^4 k^3 / 384`.
#[test]
fn the_middle_reads_the_cubic_error() {
    let (tube, floor) = (cylinder(2.0), level(0.0));
    let (a, b) = (on_circle(2.0, 0.0, 0.1), on_circle(2.0, 0.0, 0.3));
    let at = |s: &MarchSample| heading((&tube, &floor), s, 1.0).expect("crossing square");
    let span = Span {
        surfaces: (&tube, &floor),
        holds: Holds::Crossing,
        from: (&b, at(&b)),
        to: (&a, at(&a)),
    };
    let off = span.strays().expect("regular");
    let h: f64 = 2.0 * 0.2;
    let known = h.powi(4) / (8.0 * 384.0);
    assert!((off / known - 1.0).abs() < 0.05, "{off:.3e} vs {known:.3e}");
    // Far past the tolerance: taken again, shorter, and one short enough
    // is kept with the next step longer.
    assert!(span.judge(h, 1e-8, 0.0).is_err());
    let c = on_circle(2.0, 0.0, 0.3 - 1e-3);
    let short = Span {
        surfaces: (&tube, &floor),
        holds: Holds::Crossing,
        from: (&b, at(&b)),
        to: (&c, at(&c)),
    };
    assert_eq!(short.judge(2e-3, 1e-8, 0.0), Ok(6e-3));
}

/// Two arms a hundredth apart: a step from one to the other is refused,
/// though both its ends stand on the curve and it runs along both.
#[test]
fn a_step_onto_the_next_arm_is_refused() {
    // The tube of radius 1 cut along its axis by a plane 5e-3 under its
    // top: two rulings, 0.2 apart; a slab nearer the top brings them close.
    let tube = cylinder(1.0);
    let depth: f64 = 1.25e-5;
    let half = (1.0 - (1.0 - depth) * (1.0 - depth)).sqrt();
    let wall = SurfaceGeometry::Plane {
        origin: Point3::new(1.0 - depth, 0.0, 0.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
        u_axis: Vec3::new(0.0, 1.0, 0.0),
        v_axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let sample = |y: f64, z: f64| MarchSample {
        u1: y.atan2(1.0 - depth),
        v1: z,
        u2: y,
        v2: z,
        point: Point3::new(1.0 - depth, y, z),
    };
    let (a, b, c) = (sample(half, 0.0), sample(-half, 0.1), sample(half, 0.1));
    let along = heading((&tube, &wall), &a, 1.0).expect("crossing");
    let to = |s: &MarchSample, turned: bool| {
        let mut h = heading((&tube, &wall), s, if turned { -1.0 } else { 1.0 }).expect("crossing");
        if turned {
            h.along = along.along;
        }
        h
    };
    let span = |s, h| Span {
        surfaces: (&tube, &wall),
        holds: Holds::Crossing,
        from: (&a, along),
        to: (s, h),
    };
    assert!(
        span(&b, to(&b, false)).judge(0.1, 1e-8, 0.0).is_err(),
        "the arms run opposite ways"
    );
    assert!(
        span(&b, to(&b, true)).judge(0.1, 1e-8, 0.0).is_err(),
        "the middle is on neither"
    );
    assert!(span(&c, to(&c, false)).judge(0.1, 1e-8, 0.0).is_ok());
}

/// A curve that leaves its window and comes back between two samples has
/// left it.
#[test]
fn a_dip_out_of_the_window_is_seen() {
    let (tube, floor) = (cylinder(1.0), level(0.0));
    let (a, b) = (on_circle(1.0, 0.0, -0.1), on_circle(1.0, 0.0, 0.1));
    let at = |s: &MarchSample| heading((&tube, &floor), s, -1.0).expect("crossing");
    let mut span = Span {
        surfaces: (&tube, &floor),
        holds: Holds::Crossing,
        from: (&a, at(&a)),
        to: (&b, at(&b)),
    };
    if span.from.1.along.y < 0.0 {
        let turn = |s: &MarchSample| heading((&tube, &floor), s, 1.0).expect("crossing");
        span.from.1 = turn(&a);
        span.to.1 = turn(&b);
    }
    let free = (f64::NEG_INFINITY, f64::INFINITY);
    // The circle's x reaches 1 at the middle, 0.995 at the ends.
    let windows = |x: f64| [free, (-1.0, 1.0), (-1.0, x), (-1.0, 1.0)];
    let part = span.leaves(windows(0.998)).expect("leaves");
    assert!((part - 0.5).abs() < 0.1, "at {part}");
    assert_eq!(span.leaves(windows(1.1)), None);
}
