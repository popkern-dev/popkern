//! The stamp census: how a body's tolerances stand against the
//! tolerant modelling contract (tolerant-modeling-foundations §1.1).
//!
//! For one body: its explicit stamps by kind; violations of contract
//! item 1 (a vertex's ball holds each edge end and the edge's tube,
//! |end − v| + t_e ≤ t_v) split into ends past the ball itself (the
//! closure part) and ends inside the ball whose tube reaches past it
//! (the ordering part); item 2 (an edge's tolerance covers its fins'
//! deviation, faces carrying none) as under-stamped edges; vertices
//! stamped past ten times the linear tolerance; and, at the reference
//! density, fins where the production measure reads below a denser
//! one (the measure's own audit). A structured report for corpus runs
//! and tests: nothing here prints.

use crate::tolerance::Tolerance;
use serde::{Deserialize, Serialize};

use super::brep::BRep;
use super::tolerance_measure::MeasureDensity;
use crate::topology::VertexHandle;

/// Stations of the census's reference measure.
pub const REFERENCE_STATIONS: usize = 1024;

/// Explicit stamps of one entity kind.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct StampCount {
    /// Entities of the kind.
    pub entities: usize,
    /// Entities with an explicit tolerance.
    pub explicit: usize,
    /// The largest explicit tolerance (0 when none).
    pub max: f64,
}

impl StampCount {
    fn add(&mut self, stamp: Option<f64>) {
        self.entities += 1;
        if let Some(t) = stamp {
            self.explicit += 1;
            self.max = self.max.max(t);
        }
    }
}

/// One body's census.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ToleranceCensus {
    /// The body's linear tolerance.
    pub linear: f64,
    /// Vertex stamps.
    pub vertices: StampCount,
    /// Edge stamps.
    pub edges: StampCount,
    /// Face stamps (the contract has none).
    pub faces: StampCount,
    /// Fins without a measurable image (no curve, pcurve or surface).
    pub unmeasured_fins: usize,
    /// Item 1, closure part: fin ends farther from their vertex than its
    /// tolerance.
    pub ends_past_ball: usize,
    /// Item 1, ordering part: fin ends within their vertex's ball whose
    /// edge's tube reaches past it.
    pub tubes_past_ball: usize,
    /// Item 2: edges whose tolerance is below their largest fin
    /// deviation.
    pub under_stamped_edges: usize,
    /// The largest ratio of an under-stamped edge's deviation to its
    /// tolerance (0 when none).
    pub worst_under_stamp: f64,
    /// Vertices stamped past ten times the linear tolerance.
    pub large_vertices: usize,
    /// Fins whose reference measure exceeds both the production measure
    /// and the linear reach (an excess that could change a stamp; only
    /// counted by [`BRep::tolerance_census_audited`]).
    pub audit_excesses: usize,
    /// The largest such excess (0 when none).
    pub worst_audit_excess: f64,
    /// Fins whose reference measure exceeds their edge's tolerance (the
    /// edge under-stamped by the denser reading; only counted by
    /// [`BRep::tolerance_census_audited`]). A sampled measure reads a
    /// lower bound of the true deviation; the stamp's margin over it is
    /// what must cover the rest.
    #[serde(default)]
    pub audit_past_stamp: usize,
}

impl ToleranceCensus {
    /// Whether the body holds contract items 1 and 2.
    pub fn holds_contract(&self) -> bool {
        self.ends_past_ball == 0 && self.tubes_past_ball == 0 && self.under_stamped_edges == 0
    }
}

/// `d` within `t` with the rounding allowance every placement decision
/// reads.
fn within(d: f64, t: f64) -> bool {
    d <= t * (1.0 + crate::tolerance::LINEAR_ROUNDING) + f64::EPSILON * (1.0 + d.abs())
}

impl BRep {
    /// The body's census at production density (no audit).
    pub fn tolerance_census(&self) -> ToleranceCensus {
        self.census_with(false)
    }

    /// The census with the measure's audit against
    /// [`REFERENCE_STATIONS`] stations per fin (about sixteen times the
    /// production cost per fin).
    pub fn tolerance_census_audited(&self) -> ToleranceCensus {
        self.census_with(true)
    }

    fn census_with(&self, audit: bool) -> ToleranceCensus {
        let linear = Tolerance::default().linear();
        let mut c = ToleranceCensus {
            linear,
            ..ToleranceCensus::default()
        };
        for v in self.vertices.values() {
            c.vertices.add(v.tolerance);
            if v.tolerance.is_some_and(|t| t > 10.0 * linear) {
                c.large_vertices += 1;
            }
        }
        for f in self.faces.values() {
            c.faces.add(f.tolerance);
        }
        let reference = MeasureDensity::reference(REFERENCE_STATIONS);
        for (eh, e) in &self.edges {
            c.edges.add(e.tolerance);
            let t_e = self.edge_tolerance(eh);
            // The tube a vertex's ball must hold: a stamp past the reach;
            // an edge at its default is precise data.
            let tube = Tolerance::default().own_tolerance(e.tolerance);
            let mut worst = 0.0_f64;
            for h in self.edge_fins(eh) {
                let Some(m) = self.fin_measure(h) else {
                    c.unmeasured_fins += 1;
                    continue;
                };
                if m.deviation.is_finite() {
                    worst = worst.max(m.deviation);
                }
                let ends = [
                    (Some(self.half_edges[h].origin), m.origin_gap),
                    (self.fin_destination(h), m.destination_gap),
                ];
                for (v, gap) in ends {
                    let Some(v) = v else { continue };
                    let t_v = self.vertex_tolerance(v);
                    if !within(gap, t_v) {
                        c.ends_past_ball += 1;
                    } else if !within(gap + tube, t_v) {
                        c.tubes_past_ball += 1;
                    }
                }
                if audit && let Some(r) = self.fin_measure_at(h, reference) {
                    let excess = r.deviation - m.deviation;
                    if !within(
                        r.deviation,
                        m.deviation.max(Tolerance::default().linear_reach()),
                    ) {
                        c.audit_excesses += 1;
                        c.worst_audit_excess = c.worst_audit_excess.max(excess);
                    }
                    if !within(r.deviation, t_e.max(Tolerance::default().linear_reach())) {
                        c.audit_past_stamp += 1;
                    }
                }
            }
            if !within(worst, t_e) {
                c.under_stamped_edges += 1;
                c.worst_under_stamp = c.worst_under_stamp.max(worst / t_e);
            }
        }
        c
    }

    /// The vertex fin `h` ends at: its loop successor's origin (a mate
    /// in a non-manifold ring may run the same way, so it cannot say).
    pub(crate) fn fin_destination(
        &self,
        h: crate::topology::HalfEdgeHandle,
    ) -> Option<VertexHandle> {
        let he = self.half_edges.get(h)?;
        self.half_edges.get(he.next).map(|n| n.origin)
    }
}

#[cfg(test)]
#[path = "tolerance_census_tests.rs"]
mod tests;
