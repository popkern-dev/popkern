//! The export's declared uncertainty.

use std::sync::Arc;

use popkern_core::resolution::LINEAR;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::declared_uncertainty;
use crate::step::document::{
    OpaqueBag, RepresentationContext, ShapeRep, ShapeRepKind, StepDocument, StepProductNode,
    UnitContext,
};

fn doc_of(body: BRep) -> StepDocument {
    StepDocument {
        products: vec![StepProductNode {
            name: "p".into(),
            id: "p".into(),
            children: Vec::new(),
            shapes: vec![Arc::new(ShapeRep {
                kind: ShapeRepKind::AdvancedBrep,
                solids: vec![body],
                context: RepresentationContext::default(),
                non_brep_items: Vec::new(),
            })],
            metadata: Default::default(),
        }],
        roots: vec![0],
        units: UnitContext::default(),
        opaque_bag: OpaqueBag::default(),
    }
}

#[test]
fn an_exact_body_declares_the_document_uncertainty() {
    let r = declared_uncertainty(&doc_of(BRep::unit_cube(Tolerance::default()).unwrap()));
    assert_eq!(r.declared_uncertainty, LINEAR);
    assert!(r.mismatches.is_empty());
}

#[test]
fn a_stamp_within_ten_tolerances_is_declared() {
    // Failing state: the export declared the resolution whatever its
    // entities held.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let e = b.edges.keys().next().unwrap();
    b.edges[e].tolerance = Some(5.0 * LINEAR);
    let r = declared_uncertainty(&doc_of(b));
    assert_eq!(r.declared_uncertainty, 5.0 * LINEAR);
    assert!(r.mismatches.is_empty());
}

#[test]
fn a_coarse_stamp_is_reported_not_declared() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let mut keys = b.edges.keys();
    let (e1, e2) = (keys.next().unwrap(), keys.next().unwrap());
    b.edges[e1].tolerance = Some(5.0 * LINEAR);
    b.edges[e2].tolerance = Some(100.0 * LINEAR);
    let r = declared_uncertainty(&doc_of(b));
    assert_eq!(r.declared_uncertainty, 5.0 * LINEAR);
    assert_eq!(r.mismatches.len(), 1);
    assert_eq!(r.mismatches[0].tolerance, 100.0 * LINEAR);
}
