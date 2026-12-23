//! A pin standing in a plate's enclosed window, 2.7e-3 into the window
//! wall: its cap circles cross only the window's rim on the plate's
//! faces, mostly inside the hole.

use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::BRep;

use crate::{BoolOperation, PointClassification};

const DEPTH: f64 = 2.7e-3;

fn plate_and_pin() -> (BRep, BRep) {
    let plate = BRep::prism(
        &[
            Point3::new(-10.0, -10.0, 0.0),
            Point3::new(10.0, -10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(-10.0, 10.0, 0.0),
        ],
        Vec3::new(0.0, 0.0, 1.0),
        4.0,
    )
    .expect("plate");
    let window = BRep::cylinder(5.0, 6.0)
        .expect("window")
        .transform(&Transform3::translation(0.0, 0.0, -1.0))
        .expect("through");
    let plate = crate::boolean(BoolOperation::Subtraction, plate, window, None).expect("window");
    let pin = BRep::cylinder(1.6, 6.0)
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
    let (plate, pin) = plate_and_pin();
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
        let body = crate::boolean(op, plate.clone(), pin.clone(), None)
            .unwrap_or_else(|e| panic!("{op:?}: {e}"));
        assert!(
            body.validate_all().is_empty(),
            "{op:?}: {:?}",
            body.validate_all()
        );
        let boxes = crate::intersect::compute_face_aabbs(&body);
        for (p, inside) in points.into_iter().zip(want) {
            let got = crate::classify::point_in_solid_final(&p, &body, &boxes);
            let want = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(got.known(), Some(want), "{op:?} at {p:?}");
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
    let ball = |r: f64, at: Vec3, turn: f64| {
        BRep::sphere(r)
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
            None,
        )
        .expect("joined");
        // Its centre on the shared rim, which it then crosses twice.
        let r = 0.75_f64.sqrt();
        let third = ball(0.5, Vec3::new(0.5, r * a.pcos(), r * a.psin()), 1.9);
        let joined = crate::boolean(BoolOperation::Union, pair, third, None)
            .unwrap_or_else(|e| panic!("turn {k}: {e}"));
        assert!(joined.validate_all().is_empty(), "turn {k}");
        assert_eq!(joined.faces.len(), 3, "turn {k}");
    }
}

/// A record whose crossings with the window's rim cannot be computed (its
/// parameter window is empty) lies across the rim all the same: "could
/// not tell" was read as "does not cross", which drops it by a vote.
#[test]
fn a_record_that_cannot_be_intersected_is_not_said_to_miss_the_rim() {
    let (plate, _) = plate_and_pin();
    let holed = plate
        .faces
        .iter()
        .find(|(_, f)| !f.inner_loops.is_empty())
        .map(|(h, _)| h)
        .expect("a face with the window's rim");
    // The middle of the rim, in the chart.
    let boundary = crate::clip::face_uv_inner_boundary_refs(&plate, holed);
    let (mut middle, mut count) = ([0.0, 0.0], 0.0);
    for (_, pc) in boundary.iter().flatten() {
        let (a, b) = pc.parameter_range();
        for k in 0..8 {
            let at = pc.point_at(a + (b - a) * f64::from(k) / 8.0);
            middle = [middle[0] + at.x, middle[1] + at.y];
            count += 1.0;
        }
    }
    let (u, v) = (middle[0] / count, middle[1] / count);
    let line = |knots: [f64; 4], off: f64| popkern_core::geometry::nurbs_curve::NurbsCurve {
        degree: 1,
        control_points: vec![
            Point3::new(u - 10.0, v + off, 0.0),
            Point3::new(u + 10.0, v + off, 0.0),
        ],
        weights: vec![1.0; 2],
        knots: knots.to_vec(),
    };
    let tolerance = popkern_core::tolerance::Tolerance::default();
    let crosses = |c| super::crosses_inner_loop(&plate, holed, &c, &tolerance);
    assert!(crosses(line([0.0, 0.0, 1.0, 1.0], 0.0)));
    assert!(!crosses(line([0.0, 0.0, 1.0, 1.0], 100.0)));
    assert!(crosses(line([0.5; 4], 0.0)));
}
