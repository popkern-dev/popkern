use super::residue_ends_on_owner_boundary;
use popkern_core::geometry::Point3;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

fn line(a: Point3, b: Point3) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![a, b],
        weights: vec![1.0, 1.0],
    }
}

/// The unit cube's top face (z = 1, x and y over [0, 1]).
fn top_face(cube: &BRep) -> FaceHandle {
    let top = cube.faces.keys().find(|&f| {
        let ps = cube.face_outer_loop_positions(f);
        !ps.is_empty() && ps.iter().all(|p| (p.z - 1.0).abs() < 1e-12)
    });
    top.unwrap_or_else(|| panic!("the unit cube has a top face"))
}

#[test]
fn a_residue_from_the_records_domain_start_inside_its_owner_is_not_on_its_boundary() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    // The record starts at the face's centre: the other face's box cut
    // it there, so the owner's window opens at the domain start with no
    // crossing.
    let record = line(Point3::new(0.5, 0.5, 1.0), Point3::new(2.0, 0.5, 1.0));
    let t_exit = 1.0 / 3.0; // x = 1, the face's edge
    assert!(!residue_ends_on_owner_boundary(
        &cube,
        face,
        &record,
        (0.0, t_exit)
    ));
}

#[test]
fn a_residue_from_a_domain_start_on_its_owners_edge_is_kept() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let record = line(Point3::new(0.0, 0.5, 1.0), Point3::new(2.0, 0.5, 1.0));
    assert!(residue_ends_on_owner_boundary(
        &cube,
        face,
        &record,
        (0.0, 0.5)
    ));
}

#[test]
fn a_residue_between_crossings_is_not_rechecked() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    // Both ends strictly inside the domain: they came from the trim's
    // crossings (or a shared cut), whatever the point there.
    let record = line(Point3::new(-1.0, 0.5, 1.0), Point3::new(3.0, 0.5, 1.0));
    assert!(residue_ends_on_owner_boundary(
        &cube,
        face,
        &record,
        (0.3, 0.4)
    ));
}

/// A record cut a few tolerances short of its owner's edge still runs
/// edge to edge within the trim test's boundary band (scene 218: three
/// tolerances short, and dropping it left two faces crossing); twenty
/// tolerances short it stops inside.
#[test]
fn a_domain_end_within_the_boundary_band_is_on_the_boundary() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let tol = cube.tolerance.linear();
    let from = |inset: f64| line(Point3::new(inset, 0.5, 1.0), Point3::new(2.0, 0.5, 1.0));
    assert!(residue_ends_on_owner_boundary(
        &cube,
        face,
        &from(3.0 * tol),
        (0.0, 0.4)
    ));
    assert!(!residue_ends_on_owner_boundary(
        &cube,
        face,
        &from(20.0 * tol),
        (0.0, 0.4)
    ));
}

/// A closed record's domain ends are one point: a span reaching them
/// runs on through the closure, with no end there (scene 222: dropping
/// such spans left the partition crossing a face's corners).
#[test]
fn a_closed_records_domain_ends_are_not_ends() {
    let cube = BRep::unit_cube(Tolerance::default()).expect("unit cube");
    let face = top_face(&cube);
    let p = |x: f64, y: f64| Point3::new(x, y, 1.0);
    let ring = NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0],
        control_points: vec![p(0.4, 0.4), p(0.6, 0.4), p(0.5, 0.6), p(0.4, 0.4)],
        weights: vec![1.0; 4],
    };
    assert!(residue_ends_on_owner_boundary(
        &cube,
        face,
        &ring,
        (0.0, 0.5)
    ));
}
