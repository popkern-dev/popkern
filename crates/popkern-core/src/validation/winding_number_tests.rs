//! The settled winding number against points whose place is known.

use super::*;

fn held(body: &BRep, p: (f64, f64, f64)) -> Answer<bool> {
    body.material_holds(Point3::new(p.0, p.1, p.2))
}

/// Points just off each kind of face, a millionth of the body away on
/// either side: a fixed grid read a point that close to a face as half
/// inside.
#[test]
fn points_close_to_a_face_are_read_on_their_own_side() {
    let cylinder = BRep::cylinder(1.0, 2.0).unwrap();
    let sphere = BRep::sphere(1.0).unwrap();
    let torus = BRep::torus(3.0, 1.0).unwrap();
    let cube = BRep::unit_cube().unwrap();
    for gap in [0.3, 1e-2, 1e-4, 1e-6] {
        let (i, o) = (1.0 - gap, 1.0 + gap);
        let (c, s) = (0.8, 0.6);
        for (body, inside, outside) in [
            (&cylinder, (i * c, i * s, 1.1), (o * c, o * s, 1.1)),
            (&cylinder, (0.2, 0.3, 2.0 - gap), (0.2, 0.3, 2.0 + gap)),
            (&sphere, (0.0, i * c, i * s), (0.0, o * c, o * s)),
            (
                &torus,
                ((3.0 + i) * c, (3.0 + i) * s, 0.0),
                ((3.0 + o) * c, (3.0 + o) * s, 0.0),
            ),
            (&cube, (0.4, i, 0.3), (0.4, o, 0.3)),
        ] {
            assert_eq!(
                held(body, inside),
                Answer::Known(true),
                "{inside:?} gap {gap}"
            );
            assert_eq!(
                held(body, outside),
                Answer::Known(false),
                "{outside:?} gap {gap}"
            );
        }
    }
}

/// On a face half the space is inside; a body with a face missing does
/// not close. Neither is a whole number.
#[test]
fn a_point_on_a_face_and_an_open_body_are_undecided() {
    let cube = BRep::unit_cube().unwrap();
    let unsettled = |a: Answer<bool>| {
        matches!(
            a,
            Answer::Undecided(UndecidedReason::WindingUnsettled { .. })
        )
    };
    assert!(unsettled(held(&cube, (0.4, 0.3, 1.0))));
    let mut open = cube.clone();
    let missing = open.faces.keys().next().unwrap();
    open.set_face_surface(missing, None);
    assert!(unsettled(held(&open, (0.5, 0.5, 0.5))));
}
