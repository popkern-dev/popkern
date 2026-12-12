//! Tolerance hierarchy management.
//!
//! B-Rep tolerances follow the tolerant modelling contract: a vertex's
//! ball holds its edges' ends and tubes, an edge's tube its distance to
//! its faces (vertex >= edge >= face; faces carry none,
//! docs/decisions/2026-12-09-tolerance-ordering.md). Healing reads and
//! enforces it through the tolerance policy (`topology::tolerance_policy`)
//! and the one measure; it never shrinks a stamp.

use crate::healing::diagnostics::EntityRef;
use crate::healing::options::ToleranceBounds;
use crate::topology::tolerance_policy::Touched;
use crate::topology::{BRep, EdgeHandle};

/// Record of a single tolerance adjustment.
#[derive(Debug, Clone)]
pub struct ToleranceAdjustment {
    /// The entity whose tolerance changed.
    pub entity: EntityRef,
    /// Its explicit tolerance before (`None`: the body's default).
    pub old_tolerance: Option<f64>,
    /// Its tolerance after.
    pub new_tolerance: f64,
}

/// Suggest a tolerance for an edge: its measured inconsistency with its
/// fins' images (the one measure). `None` when it measures nothing (no
/// curve, no fin image, or exact).
pub fn suggest_tolerance(brep: &BRep, edge: EdgeHandle) -> Option<f64> {
    brep.edges.get(edge)?.curve.as_ref()?;
    let d = brep.edge_inconsistency(edge);
    (d > 0.0).then_some(d)
}

/// Enforce the contract on every edge and vertex: the tolerance policy
/// settles each from its measured geometry (an edge under a legacy face
/// stamp takes at least it). Returns every change.
pub fn enforce_tolerance_hierarchy(brep: &mut BRep) -> Vec<ToleranceAdjustment> {
    let before_v: Vec<_> = brep
        .vertices
        .iter()
        .map(|(k, v)| (k, v.tolerance))
        .collect();
    let before_e: Vec<_> = brep.edges.iter().map(|(k, e)| (k, e.tolerance)).collect();
    let mut touched = Touched::all(brep);
    for f in brep.faces.values() {
        let Some(t) = f.tolerance else { continue };
        for lh in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            let Some(start) = brep.loops.get(lh).map(|l| l.half_edge) else {
                continue;
            };
            let mut h = start;
            for _ in 0..=brep.half_edges.len() {
                let Some(he) = brep.half_edges.get(h) else {
                    break;
                };
                touched.edge_floors.push((he.edge, t));
                h = he.next;
                if h == start {
                    break;
                }
            }
        }
    }
    brep.settle_tolerances(&touched);
    let mut out = Vec::new();
    for (v, old) in before_v {
        if brep.vertices.get(v).map(|x| x.tolerance) != Some(old) {
            out.push(ToleranceAdjustment {
                entity: EntityRef::Vertex(v),
                old_tolerance: old,
                new_tolerance: brep.vertex_tolerance(v),
            });
        }
    }
    for (e, old) in before_e {
        if brep.edges.get(e).map(|x| x.tolerance) != Some(old) {
            out.push(ToleranceAdjustment {
                entity: EntityRef::Edge(e),
                old_tolerance: old,
                new_tolerance: brep.edge_tolerance(e),
            });
        }
    }
    out
}

/// Bring every tolerance to the contract (see
/// [`enforce_tolerance_hierarchy`]). Stamps are never clamped down: a
/// stamp is the measured inconsistency it covers, and lowering it would
/// hide that (a stamp past `bounds.max_linear` is reported by precision
/// validation, `ExceedsMaxBound`); one under `bounds.min_linear` is the
/// default's business.
pub fn auto_adjust_tolerances(
    brep: &mut BRep,
    bounds: &ToleranceBounds,
) -> Vec<ToleranceAdjustment> {
    let _ = bounds;
    enforce_tolerance_hierarchy(brep)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerance::Tolerance;
    use crate::topology::BRep;

    #[test]
    fn enforce_hierarchy_on_valid_cube_is_noop() {
        let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
        let adjustments = enforce_tolerance_hierarchy(&mut brep);
        // A fresh cube has no per-entity tolerances, so the BRep default
        // applies uniformly -- no hierarchy violations.
        assert!(
            adjustments.is_empty(),
            "expected no adjustments on a fresh cube, got {}",
            adjustments.len()
        );
    }

    #[test]
    fn enforce_hierarchy_raises_vertex_tolerance() {
        let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
        // Set a high edge tolerance on the first edge.
        let edge = brep.edges.keys().next().unwrap();
        brep.edges[edge].tolerance = Some(0.1);
        // Vertices use the BRep default (1e-6), which is < 0.1.
        let adjustments = enforce_tolerance_hierarchy(&mut brep);
        assert!(
            !adjustments.is_empty(),
            "expected vertex tolerance to be raised"
        );
        // Check that affected vertices now have tolerance >= 0.1.
        let he = brep.edges[edge].half_edge;
        let origin = brep.half_edges[he].origin;
        assert!(
            brep.vertex_tolerance(origin) >= 0.1,
            "vertex tolerance should be >= edge tolerance"
        );
    }

    #[test]
    fn auto_adjust_never_clamps_a_stamp_down() {
        // The old clamp lowered a stamp past the bounds to their maximum,
        // hiding the inconsistency it covered; the stamp stays and its
        // vertices grow to hold it.
        let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
        let edge = brep.edges.keys().next().unwrap();
        brep.edges[edge].tolerance = Some(1.0);
        let bounds = ToleranceBounds::default();
        let adjustments = auto_adjust_tolerances(&mut brep, &bounds);
        assert_eq!(brep.edges[edge].tolerance, Some(1.0));
        assert_eq!(adjustments.len(), 2, "its two vertices");
    }

    #[test]
    fn suggest_tolerance_on_cube_edge() {
        let brep = BRep::unit_cube(Tolerance::default()).unwrap();
        let edge = brep.edges.keys().next().unwrap();
        // The cube's edge curves lie exactly on the adjacent plane surfaces,
        // so the suggested tolerance should be very small (or None if no curve).
        if let Some(suggested) = suggest_tolerance(&brep, edge) {
            assert!(
                suggested < 1e-3,
                "suggested tolerance {suggested} should be small for a perfect cube"
            );
        }
    }
}
