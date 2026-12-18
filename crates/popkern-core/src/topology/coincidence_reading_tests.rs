//! The coincidence reading.

use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn precise_vertices_meet_within_the_linear_tolerance() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let mut vs = b.vertices.keys();
    let (a, c) = (vs.next().unwrap(), vs.next().unwrap());
    let pa = b.vertices[a].position;
    b.vertices[c].position = pa;
    b.vertices[c].position.x += 0.9 * Tolerance::default().linear();
    assert!(b.vertices_coincide(a, c));
    b.vertices[c].position.x = pa.x + 1.1 * Tolerance::default().linear();
    assert!(!b.vertices_coincide(a, c));
}

#[test]
fn a_recorded_tolerance_past_the_reach_widens_by_sum() {
    // The retired queries read the max (entities_coincident) or the sum
    // of effective tolerances (imprecision_overlap); the reading sums
    // radii, an own tolerance past the reach counting whole.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let mut vs = b.vertices.keys();
    let (a, c) = (vs.next().unwrap(), vs.next().unwrap());
    let pa = b.vertices[a].position;
    b.vertices[c].position = pa;
    b.vertices[c].position.x += 5e-5;
    b.vertices[a].tolerance = Some(3e-5);
    b.vertices[c].tolerance = Some(3e-5);
    assert!(b.vertices_coincide(a, c));
    b.vertices[c].tolerance = Some(1e-6);
    assert!(!b.vertices_coincide(a, c), "3e-5 + 5e-7 < 5e-5");
}
