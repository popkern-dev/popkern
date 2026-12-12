//! A boolean stamps nothing it did not touch (tolerant modelling
//! contract item 5; tolerant-modeling-foundations T1).

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

/// A cube with a small box cut from one corner: the far faces and the
/// edges between them are carried untouched.
fn notched(tol: Tolerance, operand: Tolerance) -> BRep {
    let a = BRep::unit_cube(operand).unwrap();
    let b = BRep::unit_cube(operand)
        .unwrap()
        .transform(&Transform3::scale(0.25, 0.25, 0.25))
        .unwrap()
        .transform(&Transform3::translation(0.875, 0.875, 0.875))
        .unwrap();
    boolean(BoolOperation::Subtraction, a, b, tol, None).unwrap()
}

/// The result's edges lying on the cube's own far edges (both ends at
/// cube corners away from the notch).
fn far_edges(body: &BRep) -> Vec<popkern_core::topology::EdgeHandle> {
    let corner = |p: popkern_core::geometry::Point3| {
        [p.x, p.y, p.z]
            .iter()
            .all(|c| c.abs() < 1e-9 || (c - 1.0).abs() < 1e-9)
            && !(p.x > 0.5 && p.y > 0.5 && p.z > 0.5)
    };
    body.edges
        .keys()
        .filter(|&e| {
            let h = &body.half_edges[body.edges[e].half_edge];
            let m = h.mate().map(|m| body.half_edges[m].origin);
            corner(body.vertices[h.origin].position)
                && m.is_some_and(|m| corner(body.vertices[m].position))
        })
        .collect()
}

#[test]
fn carried_entities_keep_their_default_tolerance() {
    // Failing state: every served result stamped every untouched vertex,
    // edge and face with the linear tolerance.
    let tol = Tolerance::default();
    let body = notched(tol, tol);
    let far = far_edges(&body);
    assert!(far.len() >= 6, "far edges found: {}", far.len());
    for e in far {
        assert_eq!(body.edges[e].tolerance, None, "edge {e:?} was stamped");
    }
    assert!(body.faces.values().all(|f| f.tolerance.is_none()));
    assert!(body.validate().is_ok());
}

#[test]
fn a_coarser_operand_keeps_its_effective_tolerance() {
    let body = notched(Tolerance::default(), Tolerance::default().with_linear(1e-4));
    for e in far_edges(&body) {
        assert_eq!(body.edges[e].tolerance, Some(1e-4), "edge {e:?}");
    }
}
