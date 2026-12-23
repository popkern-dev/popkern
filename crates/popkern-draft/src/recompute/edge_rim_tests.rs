use super::*;
use popkern_core::topology::BRep;

/// A cone's rim keeps the way its old curve ran. One without a curve says
/// no way, and was given a counter-clockwise circle all the same.
#[test]
fn a_rim_without_a_curve_is_not_given_a_direction() {
    let mut body = BRep::cone(0.01, 0.02).unwrap();
    let surface = |b: &BRep, fin| {
        let face = b.fin_face(fin).unwrap();
        b.faces[face].surface.as_ref().unwrap().geometry.clone()
    };
    let (rim, first, second) = body
        .edges
        .iter()
        .find_map(|(e, edge)| {
            let mate = body.half_edges[edge.half_edge].mate()?;
            let (a, b) = (surface(&body, edge.half_edge), surface(&body, mate));
            let planar = |s: &SurfaceGeometry| matches!(s, SurfaceGeometry::Plane { .. });
            (planar(&a) != planar(&b)).then_some((e, a, b))
        })
        .unwrap();
    let tolerance = Tolerance::default();
    let outcome = |b: &BRep| compute_edge_curve(b, rim, &first, &second, &tolerance).unwrap();
    assert!(matches!(outcome(&body), EdgeCurveOutcome::Recomputed(_)));
    body.set_edge_curve(rim, None);
    assert!(matches!(outcome(&body), EdgeCurveOutcome::Degenerate));
}
