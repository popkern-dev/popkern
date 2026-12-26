use crate::geometry::transform::Transform3;
use crate::topology::BRep;

/// A cube of side `s` with its corner at (x, x, x).
fn cube(x: f64, s: f64) -> BRep {
    let place = Transform3::translation(x, x, x).compose(&Transform3::scale_uniform(s));
    BRep::unit_cube()
        .and_then(|c| c.transform(&place))
        .expect("cube")
}

/// `a` and `b` on `a`'s one shell, as a face split leaves two lumps.
fn on_one_shell(mut a: BRep, b: &BRep) -> BRep {
    let sides = a.faces.keys().next().and_then(|f| a.face_sides(f));
    let sides = sides.expect("sides");
    let stale = a.append_body(b);
    let moved: Vec<_> = stale.faces.values().copied().collect();
    let old = a.face_sides(moved[0]).expect("sides");
    let region = a.shell_region(old.back).expect("a region");
    for f in moved {
        a.set_face_sides(f, sides);
    }
    a.take_shell(old.back);
    a.take_shell(old.front);
    a.take_region(region);
    a
}

/// Recorded failing state: before the parting, two lumps left on one shell
/// were served as one glued body, invalid (corpus YF-V 1078).
#[test]
fn two_lumps_on_one_shell_are_two_solids() {
    let mut b = on_one_shell(cube(0.0, 1.0), &cube(2.0, 1.0));
    assert!(b.validate().is_err(), "one shell in two pieces");
    assert_eq!(b.part_disconnected_shells(), 1);
    b.validate().expect("valid");
    assert_eq!(b.solid_regions().len(), 2);
}

/// A piece turned into the solid bounds its cavity, not a second solid.
#[test]
fn a_void_on_its_solids_shell_is_a_cavity() {
    let mut hole = cube(0.25, 0.5);
    hole.reverse_body_orientation();
    let mut b = on_one_shell(cube(0.0, 1.0), &hole);
    assert_eq!(b.part_disconnected_shells(), 1);
    b.validate().expect("valid");
    assert_eq!((b.solid_regions().len(), b.cavity_regions().len()), (1, 1));
}

/// A connected shell is left as it is.
#[test]
fn a_whole_shell_is_left_alone() {
    let mut b = cube(0.0, 1.0);
    assert_eq!(b.part_disconnected_shells(), 0);
}
