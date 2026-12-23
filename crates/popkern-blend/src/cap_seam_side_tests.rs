//! Which way each side of a seam runs.

use super::*;
use popkern_core::topology::BRep;

/// The two sides of a closed rim evaluated at one fraction are one
/// place: read by its ends, which tie, the backward side was taken for
/// forward and a quarter along they stood a diameter apart (PK-1424).
#[test]
fn both_sides_of_a_closed_rim_run_the_curve() {
    let cylinder = BRep::cylinder(1.0, 2.0).unwrap();
    let jets = SurfaceJetCache::default();
    for edge in cylinder.edges.keys() {
        let sides: Vec<_> = cylinder
            .radial_fins(edge)
            .into_iter()
            .map(|fin| seam_side(&cylinder, fin, &jets).expect("a side"))
            .collect();
        let [a, b] = &sides[..] else {
            panic!("two sides")
        };
        let gap = a
            .eval_fraction(0.25)
            .1
            .distance_to(&b.eval_fraction(0.25).1);
        assert!(gap < 1e-3, "{edge:?}: {gap} apart");
    }
}
