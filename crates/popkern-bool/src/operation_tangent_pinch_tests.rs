//! Which results of a tangent crossing must pinch, and where none does.

use popkern_core::geometry::transform::Transform3;
use popkern_core::mechanism::{Mechanism, with_disabled};

use super::*;
use crate::error::BoolOperation::{Intersection, Subtraction, Union};

fn tol() -> Tolerance {
    Tolerance::default()
}

/// A rod of radius `r` and length `2 half` along x, its top at z = 0,
/// shifted by `along`.
fn rod_x(r: f64, half: f64, along: f64) -> BRep {
    let up = Transform3::translation(0.0, 0.0, -half);
    let lie = Transform3::rotation_y(std::f64::consts::FRAC_PI_2);
    let place = Transform3::translation(along, 0.0, -r);
    let t = place.compose(&lie).compose(&up);
    BRep::cylinder(r, 2.0 * half)
        .unwrap()
        .transform(&t)
        .unwrap()
}

/// The same along y.
fn rod_y(r: f64, half: f64) -> BRep {
    rod_x(r, half, 0.0)
        .transform(&Transform3::rotation_z(std::f64::consts::FRAC_PI_2))
        .unwrap()
}

fn expected(op: BoolOperation, a: &BRep, b: &BRep) -> Vec<Pinch> {
    let ix = crate::intersect::find_intersections(a, b, &tol()).unwrap();
    pinches(op, (a, b), &ix.crossings, &tol())
}

/// Crossed rods of radii 1 and 2 whose tops touch: their outward normals
/// agree, so the differences pinch there and the union and common do not.
#[test]
fn agreeing_normals_pinch_the_differences() {
    let (a, b) = (rod_x(1.0, 4.0, 0.0), rod_y(2.0, 4.0));
    for (x, y) in [(&a, &b), (&b, &a)] {
        let found = expected(Subtraction, x, y);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(found[0].point.distance_to(&Point3::new(0.0, 0.0, 0.0)) < 1e-6);
    }
    assert!(expected(Union, &a, &b).is_empty());
    assert!(expected(Intersection, &a, &b).is_empty());
}

/// A block's side on a ring's inner equator from inside the hole: the
/// normals oppose, so the union and the common pinch.
#[test]
fn opposed_normals_pinch_the_union_and_the_common() {
    let ring = BRep::torus(3.0, 1.0).unwrap();
    let block = BRep::unit_cube()
        .unwrap()
        .transform(&Transform3::scale(3.0, 3.0, 3.0))
        .unwrap()
        .transform(&Transform3::translation(-1.0, -1.4, -1.3))
        .unwrap();
    for op in [Union, Intersection] {
        assert_eq!(expected(op, &ring, &block).len(), 1, "{op:?}");
    }
    assert!(expected(Subtraction, &ring, &block).is_empty());
}

/// The same rods with the thin one ending `end` past the touch: the
/// wedge along it reaches `end^2 / 4` there, 25 tolerances at 1e-3 and a
/// quarter of one at 1e-4, where it has no inside and nothing pinches.
#[test]
fn a_wedge_an_edge_ends_inside_the_tolerance_is_no_pinch() {
    let b = rod_y(2.0, 4.0);
    for (end, pinched) in [(1e-3, 1), (1e-4, 0)] {
        let a = rod_x(1.0, 2.0, end - 2.0);
        assert_eq!(expected(Subtraction, &a, &b).len(), pinched, "end {end}");
    }
}

/// A block's side on a ring's inner equator again, one edge of the side
/// passing `past` from the touch at 45 degrees. The gap there is
/// `y^2 / 4 - z^2 / 2`: along the bisector the edge ends the wedge at
/// `past^2 / 2`, and beside a branch at up to `past^2`. Recorded failing
/// state: read along the bisector alone, 0.72 of a tolerance, no pinch where
/// the wedge opens 1.44 (PT-V 10111191 served its union).
#[test]
fn a_wedge_an_edge_crosses_aslant_is_read_beside_its_branches() {
    let ring = BRep::torus(3.0, 1.0).unwrap();
    for (past, pinched) in [(1.2e-4, 1), (6.0e-5, 0)] {
        let block = BRep::unit_cube()
            .unwrap()
            .transform(&Transform3::translation(1.0, past - 1.0, -0.5))
            .unwrap()
            .transform(&Transform3::rotation_x(std::f64::consts::FRAC_PI_4))
            .unwrap();
        assert_eq!(expected(Union, &ring, &block).len(), pinched, "{past}");
    }
}

/// A contact within the pinch meets it; one past it, or none, does not.
#[test]
fn a_pinch_is_met_by_a_contact_inside_it() {
    let point = Point3::new(1.0, 2.0, 3.0);
    let p = [Pinch {
        point,
        radius: 1e-3,
    }];
    let at = |d: f64| NonManifoldContact {
        location: point + Vec3::new(d, 0.0, 0.0),
        kind: ContactKind::Edge,
    };
    assert!(unmet(&p, &[at(5e-4)]).is_empty());
    assert_eq!(unmet(&p, &[at(2e-3)]).len(), 1);
    assert_eq!(unmet(&p, &[])[0].location, point);
}

/// The negative control (`Mechanism::TangentPinches`).
#[test]
fn without_the_mechanism_nothing_is_expected() {
    let (a, b) = (rod_x(1.0, 4.0, 0.0), rod_y(2.0, 4.0));
    with_disabled(&[Mechanism::TangentPinches], || {
        assert!(expected(Subtraction, &a, &b).is_empty());
    });
}
