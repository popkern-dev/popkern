//! A shell whose inner offset touches itself at a point, served as a
//! pinch use: the tangency foundations' shell consumer (design §8.4, F3;
//! foundations plan W6.3).
//!
//! A box [-10, 10]² × [0, 10] with a spherical dent in its floor (a
//! ball of radius 4 centred at (0, 0, -1) taken away, the dent 3 deep)
//! is hollowed by an inward shell of thickness t: the cavity is the box
//! shrunk by t less the ball grown by t. Short of 3.5 the grown ball's
//! dome stands under the cavity's ceiling and the shell serves its
//! closed-form volume; at 3.5 the dome (radius 7.5, top at z = 6.5)
//! touches the ceiling's offset plane z = 6.5 at one point, (0, 0, 6.5):
//! the wall material above and the dome's material below meet there.
//! The default policy declines with a contact there
//! (`ShellError::SelfContact`); under `NonManifoldPolicy::General` the
//! shell serves one general body whose material meets itself at the
//! point, glued there as a pinch use (a vertex two fans share), valid
//! and of the closed-form volume.

use popkern_bool::NonManifoldPolicy;
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};
use popkern_shell::{ShellDirection, ShellError, ShellOptions, shell};
use std::f64::consts::PI;

/// The thickness at which the dome touches the ceiling.
const TOUCH: f64 = 3.5;

fn dented_box(place: &Transform3, tol: Tolerance) -> BRep {
    let rect = |z: f64| {
        vec![
            Point3::new(-10.0, -10.0, z),
            Point3::new(10.0, -10.0, z),
            Point3::new(10.0, 10.0, z),
            Point3::new(-10.0, 10.0, z),
        ]
    };
    let bx = BRep::polygon_frustum(&rect(0.0), &rect(10.0), tol).expect("box");
    let ball = BRep::sphere(4.0, tol)
        .and_then(|s| s.transform(&Transform3::translation(0.0, 0.0, -1.0)))
        .expect("ball");
    popkern_bool::boolean(
        popkern_bool::BoolOperation::Subtraction,
        bx,
        ball,
        tol,
        None,
    )
    .and_then(|b| b.transform(place).map_err(Into::into))
    .expect("dent")
}

/// The volume of the ball of radius `r` centred at z = -1 above the
/// plane z = `floor` (a cap of height r - 1 - floor).
fn cap_above(r: f64, floor: f64) -> f64 {
    let h = r - 1.0 - floor;
    PI * h * h * (3.0 * r - h) / 3.0
}

#[test]
fn a_shell_touching_itself_at_a_point_serves_a_pinch_use() {
    let tol = Tolerance::default();
    let turned =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.7, 0.3), 0.6)
            .expect("axis");
    let body = 4000.0 - cap_above(4.0, 0.0);
    // The body less the cavity: the box shrunk by t less the ball grown
    // by t above the cavity's floor.
    let shelled =
        |t: f64| body - ((20.0 - 2.0 * t).powi(2) * (10.0 - 2.0 * t) - cap_above(4.0 + t, t));
    let touch = Point3::new(0.0, 0.0, 10.0 - TOUCH);
    let mut problems = Vec::new();
    for (name, place) in [("identity", Transform3::identity()), ("turned", turned)] {
        let input = dented_box(&place, tol);
        let back = place.inverse().expect("inverse");
        let run = |t: f64, options: &ShellOptions| {
            shell(
                &input,
                t,
                ShellDirection::Inward,
                &[],
                &[],
                options,
                tol,
                None,
            )
        };
        match run(3.0, &ShellOptions::default()) {
            Ok(r) => {
                let v = popkern_measure::body_volume(&r.brep, &tol).expect("volume");
                if (v - shelled(3.0)).abs() > 1e-9 * shelled(3.0) {
                    problems.push(format!("{name} 3.0: volume {v} for {}", shelled(3.0)));
                }
            }
            Err(e) => problems.push(format!("{name} 3.0: declined {e}")),
        }
        match run(TOUCH, &ShellOptions::default()) {
            Err(ShellError::SelfContact { location, .. }) => {
                let p = back.apply_point(&location);
                if p.distance_to(&touch) > 1e-5 {
                    problems.push(format!("{name} {TOUCH}: contact at {p:?}"));
                }
            }
            other => problems.push(format!(
                "{name} {TOUCH}: {:?}",
                other.map(|r| r.brep.faces.len())
            )),
        }
        let general = ShellOptions::default().with_non_manifold(NonManifoldPolicy::General);
        match run(TOUCH, &general) {
            Ok(r) => {
                if let Some(first) = r.brep.validate_all().first() {
                    problems.push(format!("{name} {TOUCH} general: {first}"));
                }
                if r.brep.body_kind() != BodyKind::General {
                    problems.push(format!("{name} {TOUCH} general: {:?}", r.brep.body_kind()));
                }
                // The contact is a vertex the material meets itself at,
                // read from the topology.
                let points: Vec<Point3> = r
                    .brep
                    .contacts()
                    .iter()
                    .map(|c| back.apply_point(&c.location))
                    .collect();
                if !points.iter().any(|p| p.distance_to(&touch) < 1e-5) {
                    problems.push(format!("{name} {TOUCH} general: no contact: {points:?}"));
                }
                let v = popkern_measure::body_volume(&r.brep, &tol).expect("volume");
                if (v - shelled(TOUCH)).abs() > 1e-9 * shelled(TOUCH) {
                    problems.push(format!(
                        "{name} {TOUCH} general: volume {v} for {}",
                        shelled(TOUCH)
                    ));
                }
            }
            Err(e) => problems.push(format!("{name} {TOUCH} general: declined {e}")),
        }
    }
    assert!(problems.is_empty(), "{problems:#?}");
}
