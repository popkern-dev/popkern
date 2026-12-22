//! What an export declares about its precision (tolerant-modeling-foundations
//! T5; tolerant modelling contract item 11).
//!
//! STEP declares one length uncertainty per representation context, so a
//! body's spread of tolerances cannot be written entity by entity. The
//! export declares the document's uncertainty raised to its largest
//! vertex or edge tolerance within ten times its body's linear
//! tolerance; a larger one is not declared (it would loosen a reader's
//! sewing and coincidence for the whole file) but reported
//! ([`ToleranceMismatch`]). Stamps survive a round trip regardless: the
//! importer measures them from the geometry (`measure_and_settle`), not
//! from the declaration.

use popkern_core::precision::EntityHandle;
use popkern_core::tolerance::Tolerance;

use crate::step::document::StepDocument;

/// How far past the body's linear tolerance a stamp may raise the
/// declared uncertainty.
const DECLARE_WITHIN: f64 = 10.0;

/// An entity whose tolerance exceeds the export's declared uncertainty.
#[derive(Debug, Clone, PartialEq)]
pub struct ToleranceMismatch {
    /// Index of the product in [`StepDocument::products`].
    pub product: usize,
    /// Index of the body across the product's shapes, in order.
    pub body: usize,
    /// The vertex or edge.
    pub entity: EntityHandle,
    /// Its tolerance (millimetres, as the document's lengths).
    pub tolerance: f64,
}

/// What a STEP export declared about its precision.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StepExportReport {
    /// The length uncertainty written in the representation context.
    pub declared_uncertainty: f64,
    /// Entities whose tolerance the declaration does not cover.
    pub mismatches: Vec<ToleranceMismatch>,
}

/// The uncertainty to declare for `doc` and the entities it leaves
/// uncovered.
pub(crate) fn declared_uncertainty(doc: &StepDocument) -> StepExportReport {
    let mut declared = doc.units.context.uncertainty;
    let mut stamps: Vec<(usize, usize, EntityHandle, f64, f64)> = Vec::new();
    for (pi, product) in doc.products.iter().enumerate() {
        let mut bi = 0;
        for shape in &product.shapes {
            for brep in &shape.solids {
                let linear = Tolerance::default().linear();
                for (v, x) in &brep.vertices {
                    if let Some(t) = x.tolerance {
                        stamps.push((pi, bi, EntityHandle::Vertex(v), t, linear));
                    }
                }
                for (e, x) in &brep.edges {
                    if let Some(t) = x.tolerance {
                        stamps.push((pi, bi, EntityHandle::Edge(e), t, linear));
                    }
                }
                bi += 1;
            }
        }
    }
    let covered = stamps
        .iter()
        .filter(|s| s.3 <= DECLARE_WITHIN * s.4)
        .map(|s| s.3)
        .fold(0.0_f64, f64::max);
    declared = declared.max(covered);
    let mismatches = stamps
        .into_iter()
        .filter(|s| s.3 > declared)
        .map(|(product, body, entity, tolerance, _)| ToleranceMismatch {
            product,
            body,
            entity,
            tolerance,
        })
        .collect();
    StepExportReport {
        declared_uncertainty: declared,
        mismatches,
    }
}

#[cfg(test)]
#[path = "export_tolerance_tests.rs"]
mod tests;
