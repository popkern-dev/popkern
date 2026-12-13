//! A pin standing in a plate's enclosed window, 2.7e-3 into the window
//! wall: its cap circles cross only the window's rim on the plate's
//! faces, mostly inside the hole.

use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::{BoolOperation, PointClassification};

const DEPTH: f64 = 2.7e-3;

fn plate_and_pin(tol: Tolerance) -> (BRep, BRep) {
    let plate = BRep::prism(
        &[
            Point3::new(-10.0, -10.0, 0.0),
            Point3::new(10.0, -10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(-10.0, 10.0, 0.0),
        ],
        Vec3::new(0.0, 0.0, 1.0),
        4.0,
        tol,
    )
    .expect("plate");
    let window = BRep::cylinder(5.0, 6.0, tol)
        .expect("window")
        .transform(&Transform3::translation(0.0, 0.0, -1.0))
        .expect("through");
    let plate =
        crate::boolean(BoolOperation::Subtraction, plate, window, tol, None).expect("window");
    let pin = BRep::cylinder(1.6, 6.0, tol)
        .expect("pin")
        .transform(&Transform3::translation(5.0 - 1.6 + DEPTH, 0.0, -1.0))
        .expect("proud of the wall");
    (plate, pin)
}

/// Every operation serves valid, and points in the lens, the pin's
/// part in the window, the plate beside the lens and away from it fall
/// where each operation puts them. All three declined: the cap circles
/// dropped and the lens's records were stranded half claimed.
#[test]
fn a_pin_proud_of_an_enclosed_window_wall_serves_every_operation() {
    let tol = Tolerance::default();
    let (plate, pin) = plate_and_pin(tol);
    // The lens, the pin inside the window and the plate beside the
    // lens; then the plate far off and the pin above and below it.
    let points = [
        Point3::new(5.0 + 0.5 * DEPTH, 0.0, 2.0),
        Point3::new(5.0 - 0.5 * DEPTH, 0.0, 2.0),
        Point3::new(5.0 + 1.5 * DEPTH, 0.0, 2.0),
        Point3::new(7.0, 0.0, 2.0),
        Point3::new(3.4, 0.0, 4.5),
        Point3::new(3.4, 0.0, -0.5),
    ];
    // Rays from the window next to the lens cross the window wall's
    // notch: those points also check the classifier skips hits inside
    // it (PK-1038).
    for (op, want) in [
        (
            BoolOperation::Intersection,
            [true, false, false, false, false, false],
        ),
        (BoolOperation::Union, [true; 6]),
        (
            BoolOperation::Subtraction,
            [false, false, true, true, false, false],
        ),
    ] {
        let body = crate::boolean(op, plate.clone(), pin.clone(), tol, None)
            .unwrap_or_else(|e| panic!("{op:?}: {e}"));
        assert!(
            body.validate_all().is_empty(),
            "{op:?}: {:?}",
            body.validate_all()
        );
        let boxes = crate::intersect::compute_face_aabbs(&body);
        for (p, inside) in points.into_iter().zip(want) {
            let got = crate::classify::point_in_solid_final(&p, &body, &boxes, &tol);
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(got.ok(), Some(want), "{op:?} at {p:?}");
        }
    }
}

/// Two balls joined, and a third crossing the rim they share. Where the
/// rim meets a ball's seam it belongs to that face's outer loop, and the
/// third's circle crosses it into the other ball: both sides of the rim
/// read inside the face, the arc in the other ball was kept, and seven
/// turns of eight declined.
#[test]
fn a_ball_crossing_the_rim_of_two_joined_balls_serves_at_every_turn() {
    use popkern_core::geometry::PortableMath;
    let tol = Tolerance::default();
    let ball = |r: f64, at: Vec3, turn: f64| {
        BRep::sphere(r, tol)
            .expect("ball")
            .transform(&Transform3::rotation_x(turn))
            .expect("turned")
            .transform(&Transform3::translation(at.x, at.y, at.z))
            .expect("placed")
    };
    for k in 0..8 {
        let a = f64::from(k) * std::f64::consts::FRAC_PI_4 + 0.2;
        let pair = crate::boolean(
            BoolOperation::Union,
            ball(1.0, Vec3::new(0.0, 0.0, 0.0), 0.0),
            ball(1.0, Vec3::new(1.0, 0.0, 0.0), 0.7),
            tol,
            None,
        )
        .expect("joined");
        // Its centre on the shared rim, which it then crosses twice.
        let r = 0.75_f64.sqrt();
        let third = ball(0.5, Vec3::new(0.5, r * a.pcos(), r * a.psin()), 1.9);
        let joined = crate::boolean(BoolOperation::Union, pair, third, tol, None)
            .unwrap_or_else(|e| panic!("turn {k}: {e}"));
        assert!(joined.validate_all().is_empty(), "turn {k}");
        assert_eq!(joined.faces.len(), 3, "turn {k}");
    }
}
