//! Measured edge tolerances for producers that FIT geometry (PK-826).
//!
//! An edge's tolerance states how closely its 3-D curve and its uses'
//! pcurve images agree — the SameParameter tolerance of a STEP/OCC
//! tolerant edge. Producers that fit an edge curve or its pcurves (a
//! blend strip's contact line, an offset's re-authored trims) left the
//! default model tolerance on edges whose fit sits well outside it
//! (measured: the thickened wavy plate's blend rims, 1.43e-5 at a 1e-6
//! tolerance), and the pcurve consistency check carried a 100x band to
//! stay quiet on them. A producer now records what it built.

use super::{BRep, EdgeHandle};

impl BRep {
    /// Settle each edge's tolerance to cover its measured inconsistency
    /// with its fins' images (the one measure, `tolerance_measure`),
    /// never lowering a recorded tolerance, and its vertices' balls to
    /// hold its ends and tube (the tolerance policy). Returns the edges
    /// raised.
    ///
    /// For producer exits that fit geometry; validators read the
    /// recorded tolerance as the edge's band.
    pub fn record_measured_edge_tolerances(&mut self) -> Vec<EdgeHandle> {
        self.record_measured_edge_tolerances_except(&std::collections::BTreeSet::new())
    }

    /// [`Self::record_measured_edge_tolerances`] over every edge but
    /// `unchanged`: edges a producer carried over without re-fitting
    /// (their curve copied, their pcurves copied or re-derived by the
    /// measured projection fit, which holds a tenth of the linear
    /// tolerance). Measuring them is the whole-body cost a local
    /// operation must not pay — a boolean's 64th slot cut on a disc
    /// spent 249 ms of its 265 here (PK-826 regression).
    pub fn record_measured_edge_tolerances_except(
        &mut self,
        unchanged: &std::collections::BTreeSet<EdgeHandle>,
    ) -> Vec<EdgeHandle> {
        self.record_measured_edge_tolerances_where(|e| !unchanged.contains(&e))
    }

    /// [`Self::record_measured_edge_tolerances`] over the edges `measure`
    /// admits (a dense set's test where the unchanged edges are most of
    /// a body: a `BTreeSet` lookup per edge was a third of this pass on
    /// a 771-edge body, PK-815).
    pub fn record_measured_edge_tolerances_where(
        &mut self,
        measure: impl Fn(EdgeHandle) -> bool,
    ) -> Vec<EdgeHandle> {
        let touched = super::tolerance_policy::Touched {
            edges: self.edges.keys().filter(|&e| measure(e)).collect(),
            ..Default::default()
        };
        self.settle_tolerances(&touched).raised_edges
    }

    /// [`Self::record_measured_edge_tolerances_where`] admitting honest
    /// growth past the imprecision ceiling (`PastCeiling::Admit`): a
    /// boolean's near-tangent records carry trims 1e-3 off their curves
    /// that no refit of the trims removes.
    pub fn record_measured_edge_tolerances_admitting(
        &mut self,
        measure: impl Fn(EdgeHandle) -> bool,
    ) -> Vec<EdgeHandle> {
        self.settle_measured_edges_admitting(measure).raised_edges
    }

    /// [`Self::record_measured_edge_tolerances_admitting`] with the whole
    /// settle report: `exposed_edges` counts edges whose inconsistency
    /// passed the growth bound, left unstamped (a defect the caller must
    /// decline on, PK-911).
    pub fn settle_measured_edges_admitting(
        &mut self,
        measure: impl Fn(EdgeHandle) -> bool,
    ) -> super::tolerance_policy::SettleReport {
        let touched = super::tolerance_policy::Touched {
            edges: self.edges.keys().filter(|&e| measure(e)).collect(),
            past_ceiling: super::tolerance_policy::PastCeiling::Admit,
            ..Default::default()
        };
        self.settle_tolerances(&touched)
    }
}

#[cfg(test)]
#[path = "edge_tolerance_measure_tests.rs"]
mod tests;
