//! Where a screw drive recess goes (PK-1414): the middle of a face, a
//! point on it, and the places that are refused.
#![allow(clippy::result_large_err)]

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};
use popkern_part::Part;
use popkern_part::fastener::{DriveRecessOptions, DriveSpec, FastenerError};
use popkern_part::prelude::*;

const DOWN: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: -1.0,
};

fn plate() -> Part {
    Profile::on(Plane::XY)
        .rect(60.0, 60.0)
        .extrude(30.0)
        .expect("plate")
}

fn top() -> Point3 {
    Point3::new(0.0, 0.0, 30.0)
}

fn ball(r: f64) -> Part {
    let tol = Tolerance::default();
    Part::from_brep(BRep::sphere(r, tol).expect("ball"), tol, "ball").expect("ball")
}

fn deep(depth: f64, clearance: f64) -> DriveRecessOptions {
    DriveRecessOptions {
        depth: Some(depth),
        clearance,
        angle: 0.0,
    }
}

fn face_up(part: &Part) -> FaceHandle {
    let brep = part.brep();
    brep.faces
        .keys()
        .find(|&f| {
            brep.face_outer_loop_positions(f)
                .iter()
                .all(|p| (p.z - 30.0).abs() < 1e-9)
        })
        .expect("the top")
}

fn bounds(part: &Part) -> ([f64; 3], [f64; 3]) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (_, v) in part.brep().vertices.iter() {
        for (i, x) in [v.position.x, v.position.y, v.position.z]
            .into_iter()
            .enumerate()
        {
            lo[i] = lo[i].min(x);
            hi[i] = hi[i].max(x);
        }
    }
    (lo, hi)
}

/// A face is entered at its middle or at the point nearest the one given,
/// however far off that is.
#[test]
fn a_face_is_entered_square_at_its_middle_or_a_point() {
    let tol = Tolerance::default();
    let host = Profile::on(Plane::XY)
        .polygon(&[
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, 16.0),
            (16.0, 16.0),
            (16.0, 40.0),
            (0.0, 40.0),
        ])
        .extrude(30.0)
        .expect("an L");
    let face = face_up(&host);
    let axis = |near| popkern_fastener::drive::drive_axis_on_face(host.brep(), face, near, tol);
    // A 30 x 16 and a 16 x 24 rectangle, centred on (15, 8) and (8, 28).
    let (a, b) = (480.0, 384.0);
    let middle = Point3::new(
        (a * 15.0 + b * 8.0) / (a + b),
        (a * 8.0 + b * 28.0) / (a + b),
        30.0,
    );
    let (o, d) = axis(None).expect("the middle");
    assert!(o.distance_to(&middle) < 1e-9, "{o:?} for {middle:?}");
    assert!((d - DOWN).length() < 1e-9, "into the material: {d:?}");
    let (o, d) = axis(Some(Point3::new(20.0, 5.0, 45.0))).expect("a point");
    assert!(o.distance_to(&Point3::new(20.0, 5.0, 30.0)) < 1e-9);
    assert!((d - DOWN).length() < 1e-9, "into the material: {d:?}");
    let Err(FastenerError::DrivePlacement { .. }) = axis(Some(Point3::new(25.0, 35.0, 30.0)))
    else {
        panic!("a point off the face is refused");
    };
    let spec = DriveSpec::parse("T10").expect("T10").in_length_unit(1.0);
    let at = Some(Point3::new(20.0, 5.0, 30.0));
    let cut = host
        .drive_recess_on_face(&spec, face, at, &DriveRecessOptions::default())
        .expect("cut");
    assert_eq!(bounds(&cut), bounds(&host));
}

/// A half ball is entered at its pole: its rim's centre is the ball's own,
/// as near to every point of it as to the pole.
#[test]
fn a_dome_is_entered_at_its_pole() {
    let tol = Tolerance::default();
    let half = ball(9.0)
        .intersect(
            &Profile::on(Plane::XY)
                .rect(40.0, 40.0)
                .extrude(20.0)
                .expect("block"),
        )
        .expect("half");
    let dome = half
        .brep()
        .faces
        .iter()
        .find(|(_, f)| {
            f.surface.as_ref().is_some_and(|s| {
                matches!(
                    s.geometry,
                    popkern_core::geometry::surface::SurfaceGeometry::Sphere { .. }
                )
            })
        })
        .map(|(h, _)| h)
        .expect("the dome");
    let (o, d) =
        popkern_fastener::drive::drive_axis_on_face(half.brep(), dome, None, tol).expect("pole");
    assert!(o.distance_to(&Point3::new(0.0, 0.0, 9.0)) < 1e-9, "{o:?}");
    assert!((d - DOWN).length() < 1e-9, "{d:?}");
}

/// A cylinder's wall has no middle: it asks for a point.
#[test]
fn a_wrapped_face_asks_for_a_point() {
    let tol = Tolerance::default();
    let rod = Profile::on(Plane::XY)
        .circle(10.0)
        .extrude(30.0)
        .expect("rod");
    let wall = rod
        .brep()
        .faces
        .keys()
        .find(|&f| {
            let zs = rod.brep().face_outer_loop_positions(f);
            zs.iter().any(|p| p.z < 1.0) && zs.iter().any(|p| p.z > 29.0)
        })
        .expect("the wall");
    let axis = |near| popkern_fastener::drive::drive_axis_on_face(rod.brep(), wall, near, tol);
    let Err(FastenerError::DrivePlacement { detail }) = axis(None) else {
        panic!("no middle");
    };
    assert!(detail.contains("give a point"), "{detail}");
    let (o, d) = axis(Some(Point3::new(0.0, 14.0, 12.0))).expect("a point");
    assert!(o.distance_to(&Point3::new(0.0, 10.0, 12.0)) < 1e-9);
    assert!((d - Vec3::new(0.0, -1.0, 0.0)).length() < 1e-9);
}

/// A recess that misses the material, opens under it, or has no room for
/// its own point is refused and the part is left as it was.
#[test]
fn impossible_recesses_are_refused() {
    let host = plate();
    let hex = DriveSpec::parse("H5").expect("H5").in_length_unit(1.0);
    let reason =
        |origin: Point3, direction: Vec3, options: DriveRecessOptions, spec: DriveSpec| match host
            .drive_recess(&spec, origin, direction, &options)
        {
            Err(PartError::Fastener { source, .. }) => *source,
            Err(e) => panic!("a fastener reason, not {e}"),
            Ok(_) => panic!("refused"),
        };
    let plain = DriveRecessOptions::default();
    for (origin, direction) in [
        // Pointing out of the surface, and beside the part.
        (top(), Vec3::new(0.0, 0.0, 1.0)),
        (Point3::new(200.0, 0.0, 30.0), DOWN),
        // Starting deep inside.
        (Point3::new(0.0, 0.0, 15.0), DOWN),
    ] {
        let e = reason(origin, direction, plain, hex);
        assert!(matches!(e, FastenerError::DrivePlacement { .. }), "{e}");
    }
    for options in [deep(-1.0, 0.0), deep(1.0, -0.1), deep(f64::NAN, 0.0)] {
        let e = reason(top(), DOWN, options, hex);
        assert!(matches!(e, FastenerError::InvalidSpec { .. }), "{e}");
    }
    let cross = DriveSpec::parse("PH4").expect("PH4").in_length_unit(1.0);
    let e = reason(top(), DOWN, deep(0.5, 0.0), cross);
    assert!(
        matches!(e, FastenerError::InvalidSpec { field: "depth", .. }),
        "{e}"
    );
}
