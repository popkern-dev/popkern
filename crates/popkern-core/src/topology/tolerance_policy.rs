//! The tolerance policy: the one place that writes vertex and edge
//! tolerances (tolerant-modeling-foundations T1, T2; contract items 1,
//! 2, 5, 6).
//!
//! A `None` tolerance means the kernel's resolution. Producers do
//! not compute tolerances: they report what they built or moved
//! ([`Touched`]) and [`BRep::settle_tolerances`] measures it with the
//! one measure (`tolerance_measure`) and stamps it:
//!
//! - an edge touched takes the larger of its tolerance and its measured
//!   inconsistency (its largest fin deviation) with [`MEASUREMENT_MARGIN`]; an edge rebuilt (its
//!   geometry replaced) takes its measured inconsistency alone, so its
//!   stamp may shrink; an edge given only a floor takes the larger of
//!   its tolerance and the floor, unmeasured;
//! - a vertex touched, and every end of a touched edge, takes the larger
//!   of its tolerance and, over every fin ending there, the fin's end gap
//!   plus its edge's tolerance (a vertex's ball holds its edges' tubes);
//! - a value within the rounding allowance of the body's linear
//!   tolerance (its reach) is not stamped (an entity reading `None`
//!   stays `None`; a rebuilt one returns to `None`);
//! - faces carry no tolerance (docs/decisions/2026-12-09-tolerance-ordering.md).
//!
//! A fin straying past the imprecision ceiling (or the producer's gap
//! allowance, if larger) is rebuilt from its edge's curve, improve or
//! revert, before the edge is stamped: shrink by rebuilding.
//!
//! Entities not touched keep their stamps (an operation stamps nothing it
//! did not touch). An end gap past a producer's allowance is not
//! absorbed: it stays a defect the closure checks report. A producer that knows an inconsistency the measure
//! cannot see reports it as a floor (`at_least`).
//!
//! A body stored with a coarser resolution of its own would silently
//! tighten: [`BRep::stamp_defaults_at`] makes its defaults explicit as it
//! loads. [`BRep::retract_tolerances`] takes back what the geometry no
//! longer needs (`tolerance_policy_retract`).

use crate::tolerance::Tolerance;
use std::collections::{BTreeMap, BTreeSet};

use super::brep::BRep;
use crate::topology::{EdgeHandle, HalfEdgeHandle, VertexHandle};

/// The tolerance contract a body's stamps follow: 1, vertex >= edge,
/// faces none, settled by this policy (tolerant-modeling-foundations
/// T3). Bodies stored before it read 0 and are settled on load.
pub const TOLERANCE_CONTRACT: u32 = 1;

/// What the policy does with a stamp past the body's imprecision ceiling.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PastCeiling {
    /// Write it; precision validation judges it (shell, import, healing).
    #[default]
    Record,
    /// Write it and raise the ceiling to cover it when within
    /// [`GROWTH_PER_SIZE`] of the body's diagonal (honest growth of an
    /// ill-conditioned construction: near-tangent boolean records, setback
    /// rims, a conic corner); past that leave it unwritten, a defect for
    /// validation and the producer's typed gates.
    Admit,
    /// Leave it unwritten: past the ceiling (or the producer's wider
    /// allowance) a residual is a defect its own typed gates and
    /// validation must see, not a band to legitimise (blend: an
    /// off-surface mitre; an import's pcurve wrapped round its chart that
    /// no rebuild repairs).
    Expose,
}

/// What a producer built or moved, for [`BRep::settle_tolerances`].
#[derive(Debug, Clone, Default)]
pub struct Touched {
    /// Edges whose curve or fin images were built or changed.
    pub edges: BTreeSet<EdgeHandle>,
    /// Edges whose geometry was replaced whole: their stamp is measured
    /// afresh and may shrink.
    pub rebuilt: BTreeSet<EdgeHandle>,
    /// Vertices placed or moved.
    pub vertices: BTreeSet<VertexHandle>,
    /// Edge floors a producer knows beyond the measure.
    pub edge_floors: Vec<(EdgeHandle, f64)>,
    /// Vertex floors a producer knows beyond the measure.
    pub vertex_floors: Vec<(VertexHandle, f64)>,
    /// Under `Admit`, the producer's own growth bound (`None`: the body's).
    pub growth_bound: Option<f64>,
    /// The largest end gap a vertex absorbs, for every vertex: a gap
    /// past it is a defect the closure checks must see, not a tolerance
    /// (an imported file's declared precision). `None`: the body's
    /// imprecision ceiling.
    pub gap_allowance: Option<f64>,
    /// Per-vertex gap allowances, tighter than `gap_allowance` where both
    /// apply (the vertex table's grown zone at an anchor).
    pub gap_caps: Vec<(VertexHandle, f64)>,
    /// What a stamp past the ceiling becomes.
    pub past_ceiling: PastCeiling,
}

impl Touched {
    /// Every edge and vertex of `brep`, none rebuilt: the whole-body
    /// settle (import, the stored-body migration, the census).
    pub fn all(brep: &BRep) -> Self {
        Self {
            edges: brep.edges.keys().collect(),
            vertices: brep.vertices.keys().collect(),
            ..Self::default()
        }
    }

    /// Whether nothing was touched.
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
            && self.rebuilt.is_empty()
            && self.vertices.is_empty()
            && self.edge_floors.is_empty()
            && self.vertex_floors.is_empty()
    }
}

/// What a settle stamped.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SettleReport {
    /// Edges whose stamp changed.
    pub edges_stamped: usize,
    /// The edges whose stamp grew, in handle order.
    pub raised_edges: Vec<EdgeHandle>,
    /// Vertices whose stamp changed.
    pub vertices_stamped: usize,
    /// The largest stamp written (0 when none).
    pub largest: f64,
    /// Fins whose straying pcurve was rebuilt rather than stamped.
    pub fins_rebuilt: usize,
    /// The imprecision ceiling this settle raised to admit honest growth
    /// (`None` when it did not).
    pub ceiling_raised: Option<f64>,
    /// Edges left unstamped past the ceiling ([`PastCeiling::Expose`]).
    pub exposed_edges: usize,
}

/// The margin a measured stamp carries over the measure: the measure is
/// sampled and refined, not certified (certified stamps are deferred,
/// tolerant-modeling-foundations §2), and the stamp must cover the
/// stretches between its stations. Load-bearing downstream: without it
/// an edge measured just past the linear reach stayed at its default
/// and the next boolean read it as precise (three-body tier scenes
/// 13144, 7802, 8680 broke their loops in the fold's second step).
pub const MEASUREMENT_MARGIN: f64 = 1.5;

/// The largest stamp, relative to the body's diagonal, the ceiling rises
/// to admit. Measured honest growth: a conic corner fillet's edge 8e-5 of
/// its body, setback fan rims 9e-4, near-tangent boolean records 1.2e-3;
/// measured defects: blend chords and off-face mitre territory 1.5e-2 to
/// 4.5e-2 and more, trims 4.0 off their curve (PK-911). Past the bound a
/// stamp is a defect validation and the producer's typed gates refuse.
pub const GROWTH_PER_SIZE: f64 = 3e-3;

/// The model scale a linear tolerance stands for: popkern's default
/// resolution is a millionth of the model it is set for.
pub const MODEL_SCALE_PER_LINEAR: f64 = 1e6;

impl BRep {
    /// Stamp what a producer touched (module doc). Deterministic: a
    /// function of the body's geometry and `touched` alone.
    pub fn settle_tolerances(&mut self, touched: &Touched) -> SettleReport {
        // Within the rounding allowance of the linear tolerance a value is
        // the default, not a stamp.
        let reach = Tolerance::default().linear_reach();
        let mut report = SettleReport::default();
        let mut edge_floor: BTreeMap<EdgeHandle, f64> = BTreeMap::new();
        for &(e, t) in &touched.edge_floors {
            let f = edge_floor.entry(e).or_insert(0.0);
            *f = f.max(t);
        }
        let edges: BTreeSet<EdgeHandle> = touched
            .edges
            .iter()
            .chain(&touched.rebuilt)
            .chain(edge_floor.keys())
            .copied()
            .filter(|e| self.edges.contains_key(*e))
            .collect();
        let growth_bound = match touched.past_ceiling {
            PastCeiling::Admit => touched
                .growth_bound
                .unwrap_or(GROWTH_PER_SIZE * self.body_diagonal()),
            _ => f64::INFINITY,
        };
        for &e in &edges {
            let rebuilt = touched.rebuilt.contains(&e);
            let keep = if rebuilt {
                0.0
            } else {
                self.edges[e].tolerance.unwrap_or(0.0)
            };
            let floor = edge_floor.get(&e).copied().unwrap_or(0.0);
            // A floor alone is not a request to measure; a measured edge
            // projects only where its screen could raise what it keeps.
            let mut measured = if rebuilt {
                self.edge_inconsistency(e)
            } else if touched.edges.contains(&e) {
                self.edge_inconsistency_past(e, keep.max(floor).max(reach) / MEASUREMENT_MARGIN)
            } else {
                0.0
            };
            // Past what a stamp may cover (the ceiling, or a producer's
            // own allowance) a fin is a stale pcurve: rebuilt, then read
            // again (`tolerance_policy_rebuild`).
            let rebuild_at = self
                .max_imprecision
                .max(touched.gap_allowance.unwrap_or(0.0));
            if measured > rebuild_at {
                let n = self.rebuild_straying_fins(e, rebuild_at);
                if n > 0 {
                    report.fins_rebuilt += n;
                    measured = self.edge_inconsistency(e);
                }
            }
            let need = (MEASUREMENT_MARGIN * measured).max(keep).max(floor);
            // Past the ceiling, or past a producer's own allowance where that
            // is wider (an import's file precision: deviations within it are
            // facts about the file).
            // An edge whose ends sit off their vertices past the gap
            // allowance (the producer's, else the ceiling) is a defect for
            // the closure checks: neither its vertices nor its own stamp
            // absorb it (a curve written 1e-5 off its vertices to a 1e-6
            // file; an offset's spindle edge 0.2 off mid-construction).
            let gap_limit = touched.gap_allowance.unwrap_or(self.max_imprecision)
                * (1.0 + crate::tolerance::LINEAR_ROUNDING);
            if self.edge_end_gap(e) > gap_limit {
                report.exposed_edges += 1;
                continue;
            }
            let past = need
                > self
                    .max_imprecision
                    .max(touched.gap_allowance.unwrap_or(0.0));
            let exposed = match touched.past_ceiling {
                PastCeiling::Record => false,
                PastCeiling::Expose => past,
                PastCeiling::Admit => past && need > growth_bound,
            };
            if exposed {
                report.exposed_edges += 1;
                continue;
            }
            let stamp = (need > reach).then_some(need);
            if self.edges[e].tolerance != stamp {
                if stamp.unwrap_or(0.0) > self.edges[e].tolerance.unwrap_or(0.0) {
                    report.raised_edges.push(e);
                }
                self.edges.at(e).tolerance = stamp;
                report.edges_stamped += 1;
                report.largest = report.largest.max(need);
            }
        }
        // Vertices to settle: those touched, floored, and every end of a
        // settled edge.
        let mut vertices: BTreeSet<VertexHandle> = touched
            .vertices
            .iter()
            .copied()
            .chain(touched.vertex_floors.iter().map(|&(v, _)| v))
            .collect();
        for &e in &edges {
            for h in self.edge_fins(e) {
                vertices.insert(self.half_edges[h].origin);
                if let Some(d) = self.fin_destination(h) {
                    vertices.insert(d);
                }
            }
        }
        vertices.retain(|v| self.vertices.contains_key(*v));
        if vertices.is_empty() {
            if touched.past_ceiling == PastCeiling::Admit {
                self.admit_growth(&mut report, growth_bound);
            }
            return report;
        }
        let mut vertex_floor: BTreeMap<VertexHandle, f64> = BTreeMap::new();
        for &(v, t) in &touched.vertex_floors {
            let f = vertex_floor.entry(v).or_insert(0.0);
            *f = f.max(t);
        }
        let mut caps: BTreeMap<VertexHandle, f64> = BTreeMap::new();
        for &(v, c) in &touched.gap_caps {
            let slot = caps.entry(v).or_insert(f64::INFINITY);
            *slot = slot.min(c);
        }
        // Without a producer's own allowance (an import's file precision)
        // a vertex absorbs end gaps within the imprecision ceiling: a
        // larger one is a defect or a construction still in progress (a
        // spindle offset's pole vertex sits the offset distance off its
        // edges until the trim removes it), for the closure checks.
        let allowance = touched.gap_allowance.unwrap_or(self.max_imprecision);
        let fins = self.fins_ending_at(&vertices);
        for v in vertices {
            // With the reach's rounding allowance: an end evaluated again
            // later reads an ulp past the gap it was decided at (PK-1183).
            let cap = caps
                .get(&v)
                .copied()
                .unwrap_or(f64::INFINITY)
                .min(allowance)
                * (1.0 + crate::tolerance::LINEAR_ROUNDING);
            let mut need = self.vertices[v]
                .tolerance
                .unwrap_or(0.0)
                .max(vertex_floor.get(&v).copied().unwrap_or(0.0));
            for &(h, at_origin) in fins.get(&v).map(Vec::as_slice).unwrap_or(&[]) {
                let e = self.half_edges[h].edge;
                // A fin without an image (no pcurve yet) still has its
                // curve's end there.
                let gap = match self.fin_end_gaps(h) {
                    Some((o, _)) if at_origin => o,
                    Some((_, d)) => d,
                    None => self.curve_end_gap(e, v).unwrap_or(0.0),
                };
                // An edge at its default is precise data: its tube adds
                // nothing (the coincidence reading's own tolerance).
                let t_e = Tolerance::default().own_tolerance(self.edges[e].tolerance);
                // The ball always holds the tube (the ordering); a gap past
                // the allowance is a defect for the closure checks, not
                // absorbed.
                need = need.max(t_e);
                if gap.is_finite() && gap <= cap {
                    need = need.max(gap + t_e);
                }
            }
            // A vertex end gap past the bare linear tolerance is stamped
            // with the rounding allowance a later evaluation reads past
            // it by (PK-1183); within it the default holds.
            let stamp = (need > Tolerance::default().linear()).then_some(need.max(reach));
            if self.vertices[v].tolerance != stamp {
                self.vertices.at(v).tolerance = stamp;
                report.vertices_stamped += 1;
                report.largest = report.largest.max(need);
            }
        }
        if touched.past_ceiling == PastCeiling::Admit {
            self.admit_growth(&mut report, growth_bound);
        }
        report
    }

    /// The relative ceiling (contract item 10): a stamp this settle wrote
    /// past the imprecision ceiling but within `bound` (the producer's, else
    /// [`GROWTH_PER_SIZE`] of the
    /// body's diagonal raises the ceiling to cover it (recorded in the
    /// report and traced under `POPKERN_TRACE=tolerance-growth`); a larger
    /// one leaves the ceiling, and validation refuses it.
    fn admit_growth(&mut self, report: &mut SettleReport, bound: f64) {
        if report.largest <= self.max_imprecision {
            return;
        }
        let diagonal = self.body_diagonal();
        if !diagonal.is_finite() || !bound.is_finite() || report.largest > bound {
            return;
        }
        let ceiling = report.largest * 1.01;
        self.max_imprecision = ceiling;
        report.ceiling_raised = Some(ceiling);
        if crate::trace::trace_enabled("tolerance-growth") {
            eprintln!(
                "[tolerance-growth] ceiling raised to {ceiling:.3e} (body diagonal {diagonal:.3e})"
            );
        }
    }

    /// The size growth is read against: the diagonal of the box holding
    /// the body's vertices, at least the model scale its linear tolerance
    /// implies (the default resolution is a millionth of the model). A
    /// sliver result is no smaller a model: a near-tangent common lens
    /// 4e-3 across in a unit scene would have read 7.9e-5 of trim growth
    /// as 2% of its size.
    fn body_diagonal(&self) -> f64 {
        self.vertex_box_diagonal()
            .max(Tolerance::default().linear() * MODEL_SCALE_PER_LINEAR)
    }

    /// The diagonal of the box holding the body's vertices.
    fn vertex_box_diagonal(&self) -> f64 {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for v in self.vertices.values() {
            let p = v.position;
            for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[i] = lo[i].min(c);
                hi[i] = hi[i].max(c);
            }
        }
        (0..3)
            .map(|i| (hi[i] - lo[i]).max(0.0).powi(2))
            .sum::<f64>()
            .sqrt()
    }

    /// The largest end gap over edge `e`'s fins (cheap: end points only).
    fn edge_end_gap(&self, e: EdgeHandle) -> f64 {
        self.edge_fins(e)
            .into_iter()
            .filter_map(|h| self.fin_end_gaps(h))
            .map(|(a, b)| a.max(b))
            .fold(0.0, f64::max)
    }

    /// Distance from vertex `v` to the nearer end of edge `e`'s curve.
    fn curve_end_gap(&self, e: EdgeHandle, v: VertexHandle) -> Option<f64> {
        use crate::geometry::curve::CurveEval;
        let c = self.edges.get(e)?.curve.as_ref()?;
        let p = self.vertices.get(v)?.position;
        let a = c.geometry.point_at(c.t_start).distance_to(&p);
        let b = c.geometry.point_at(c.t_end).distance_to(&p);
        Some(a.min(b))
    }

    /// Settle one vertex a producer placed, with a floor it knows (a
    /// glued-away copy's tolerance, a contact point's distance).
    pub fn settle_vertex(&mut self, v: VertexHandle, floor: f64) -> SettleReport {
        let touched = Touched {
            vertices: [v].into_iter().collect(),
            vertex_floors: vec![(v, floor)],
            ..Touched::default()
        };
        self.settle_tolerances(&touched)
    }

    /// Settle one edge a producer built or glued, with a floor it knows
    /// (the distance between glued copies), and its vertices.
    pub fn settle_edge(&mut self, e: EdgeHandle, floor: f64) -> SettleReport {
        let touched = Touched {
            edges: [e].into_iter().collect(),
            edge_floors: vec![(e, floor)],
            ..Touched::default()
        };
        self.settle_tolerances(&touched)
    }

    /// Give edge `e` a floor a producer measured itself (a fit's
    /// residual), unmeasured here, and settle its vertices to hold its
    /// tube.
    pub fn floor_edge(&mut self, e: EdgeHandle, floor: f64) -> SettleReport {
        let touched = Touched {
            edge_floors: vec![(e, floor)],
            ..Touched::default()
        };
        self.settle_tolerances(&touched)
    }

    /// A body read back from before the tolerance contract (its stamps
    /// under the old vertex <= edge rule): every edge and vertex is
    /// measured and settled, so a stored document replays under the
    /// contract's validation. Format compatibility, as `derive_regions`
    /// for bodies written before regions; traced under
    /// `POPKERN_TRACE=tolerance-load`.
    pub fn settle_legacy_tolerances(&mut self) {
        if self.tolerance_contract >= TOLERANCE_CONTRACT {
            return;
        }
        let report = self.measure_and_settle();
        // The stored body passed its ceiling under the old rule; its
        // vertices' new balls (end gap plus tube) may reach past it.
        if report.largest > self.max_imprecision {
            self.max_imprecision = report.largest * 1.01;
        }
        if crate::trace::trace_enabled("tolerance-load") {
            eprintln!(
                "[tolerance-load] legacy body settled: {} edge(s), {} vertex(es), largest {:.3e}",
                report.edges_stamped, report.vertices_stamped, report.largest
            );
        }
        self.tolerance_contract = TOLERANCE_CONTRACT;
    }

    /// Measure every edge and vertex and settle them (none rebuilt).
    pub fn measure_and_settle(&mut self) -> SettleReport {
        let touched = Touched::all(self);
        self.settle_tolerances(&touched)
    }

    /// Every fin with an end at one of `vertices`: `(fin, true)` where
    /// the fin starts there, `(fin, false)` where it ends there.
    fn fins_ending_at(
        &self,
        vertices: &BTreeSet<VertexHandle>,
    ) -> BTreeMap<VertexHandle, Vec<(HalfEdgeHandle, bool)>> {
        let mut out: BTreeMap<VertexHandle, Vec<(HalfEdgeHandle, bool)>> = BTreeMap::new();
        for (h, he) in &self.half_edges {
            if vertices.contains(&he.origin) {
                out.entry(he.origin).or_default().push((h, true));
            }
            if let Some(d) = self.fin_destination(h)
                && vertices.contains(&d)
            {
                out.entry(d).or_default().push((h, false));
            }
        }
        out
    }
}

#[cfg(test)]
#[path = "tolerance_policy_tests.rs"]
mod tests;
