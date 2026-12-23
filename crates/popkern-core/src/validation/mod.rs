//! Geometric and topological validation for BRep models.

pub mod bvh;
mod cells;
mod closure;

pub use closure::NonManifoldEdgeReport;
mod curve_surface;
mod curve_surface_memo;
pub use curve_surface_memo::{clear_curve_surface_memo, curve_surface_memo_stats};
mod euler_poincare;
mod half_edge_checks;
mod local_links;
mod manifold;
mod material_sense;
mod orientation;
mod precision;
pub use material_sense::MaterialSense;
mod face_trim_query;
mod face_uv_window;
pub use face_trim_query::{FacePointContainment, FaceUvContainment};
mod region;
mod region_sense;
mod ring_order;
mod self_intersection;
pub use self_intersection::{clear_self_intersection_memo, self_intersection_memo_stats};
mod self_intersection_pair_gate;
mod windows_apart;
pub(crate) use windows_apart::{window_box, windows_apart};
mod self_intersection_trim;
mod self_intersection_twist;
mod surface_presence;
mod vertex_loops;
mod wire_shells;
pub use self_intersection_trim::InteriorOverlapSample;
mod canonical_forward;
pub mod report;
pub use report::{
    BodyCheck, CheckOutcome, CheckProfile, CheckReport, CheckRequest, ContentDigest, Defect,
    EntityRef, Findings, SkipReason,
};
mod canonical_forward_arbitration;
mod curve_window;
mod face_outline;
mod inner_loop_winding;
mod loop_period_winding;
mod pcurve_consistency;
mod pcurve_presence;
mod winding_honesty;
mod winding_honesty_among;
mod winding_number;
mod winding_seam_foot;
mod winding_singular_witness;

pub use canonical_forward::{CanonicalForwardState, CanonicalForwardVerdict};
pub use winding_honesty::FaceWindingHonesty;

use crate::error::ValidationError;
use crate::topology::BRep;

impl BRep {
    /// Run all validation checks (structural + geometric). Returns on the first failure.
    pub fn validate(&self) -> Result<(), ValidationError> {
        // The fast profile: Euler–Poincaré in its GENUS-AWARE form
        // (solids with through-holes are legitimate; contexts requiring
        // sphere-like topology call `validate_euler_poincare()`), the
        // structural checks, orientation, closure, watertightness and
        // precision, stopping at the first failure. Check 9
        // (curve-surface) is not in it: pipelines carry transient curve
        // lies mid-rewrite that later stages repair, and acceptance
        // ladders gate on this method; serving boundaries (Part,
        // `validate_all`) run it. Self-intersection, O(n²), is in
        // `validate_all` only. `check_profile(CheckProfile::Fast)` names
        // every check this leaves out.
        match self.check_profile(CheckProfile::Fast).into_first_error() {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }

    /// Collect all errors from the FAST checks — everything in
    /// [`BRep::validate`] plus the Gregory fold check, with thorough
    /// precision, but WITHOUT the O(n²) surface-surface
    /// self-intersection sweep. This is the collecting variant for
    /// in-pipeline acceptance gates (blend/apex candidate screens),
    /// which inspect structural error classes and cannot afford the
    /// full sweep: on G² NURBS blend sweeps `validate_all` does not
    /// terminate in practical time (PK-094: >16 CPU-minutes on a
    /// 5-fillet pyramid apex).
    pub fn validate_collect_fast(&self) -> Vec<ValidationError> {
        self.check_profile(CheckProfile::StructuralWithFolds)
            .into_errors()
    }

    /// Everything in [`BRep::validate_collect_fast`] EXCEPT the
    /// per-face Gregory self-intersection sweep — the sweep was
    /// measured as the binding term of fast validation on
    /// Gregory-laden bodies (~25 ms × patch count; 2.4 s on a
    /// 96-patch body, PK-273), while every other check here totals
    /// well under a millisecond. Acceptance gates that only inspect
    /// structural error classes (`BrokenCycle`/`ShellGap`/`OpenLoop`)
    /// use this variant; callers that need the Gregory verdict take
    /// [`BRep::validate_collect_fast`] or scope the sweep with
    /// [`BRep::validate_region_collect_fast`].
    pub fn validate_collect_structural(&self) -> Vec<ValidationError> {
        self.check_profile(CheckProfile::Structural).into_errors()
    }

    /// Referential integrity of the topology DAG: every loop's face
    /// must exist and own that loop (as outer or inner), and every
    /// half-edge's loop must exist. The strict Euler arithmetic used
    /// to catch dangling references only as a count imbalance; the
    /// genus-aware form (correctly) tolerates the counts, so the
    /// reference structure is validated directly.
    pub fn validate_topology_references(&self) -> Result<(), ValidationError> {
        // Anchored at HALF-EDGES: only REACHABLE topology is
        // validated. A half-edge whose loop is missing, or whose
        // loop's face is missing, is walkable corruption (the
        // mutilated-solid class: a face removed while its boundary
        // ring stays wired).
        //
        // Placement: `validate_all` ONLY — deliberately NOT in the
        // fast `validate()` / `validate_collect_fast` paths, which
        // construction operators use as MID-SURGERY checkpoints
        // where a face legitimately does not exist yet (measured:
        // running this at checkpoints flipped the pyramid3_mixed
        // exact-boundary route from Accepted to Declined). Final
        // results must pass it; intermediate states need not.
        // A wire edge's fins lie in no loop; a shell holds the edge
        // (checked below).
        let held_wires = self.held_wire_edges();
        for (heh, he) in self.half_edges.iter() {
            if !self.loops.contains_key(he.loop_) && held_wires.contains(&he.edge) {
                continue;
            }
            let Some(l) = self.loops.get(he.loop_) else {
                return Err(ValidationError::DanglingReference {
                    what: crate::error::DanglingKind::MissingLoop {
                        half_edge: heh,
                        loop_: he.loop_,
                    },
                });
            };
            if !self.faces.contains_key(l.face) {
                return Err(ValidationError::DanglingReference {
                    what: crate::error::DanglingKind::MissingFace {
                        half_edge: heh,
                        loop_: he.loop_,
                        face: l.face,
                    },
                });
            }
        }
        // Vertex-anchored counterpart (PK-509). A vertex that no
        // half-edge leaves is unreachable topology. It breaks
        // V − E + 2F − L = 2(S − G) by one, which the genus-aware
        // Euler check tolerates as an odd artifact (2G = −1), so an
        // orphan vertex used to pass `validate_all`. The only
        // legitimate isolated vertices are an acorn shell's and the
        // vertex of an empty (MVFS) loop, one per loop without
        // half-edges.
        let origins: popkern_math::hash::FastHashSet<_> = self
            .half_edges
            .values()
            .map(|he| he.origin)
            .chain(self.shells.values().filter_map(|s| s.acorn))
            .collect();
        let isolated: Vec<_> = self
            .vertices
            .keys()
            .filter(|v| !origins.contains(v))
            .collect();
        let empty_loops = self
            .loops
            .values()
            .filter(|l| !self.half_edges.contains_key(l.half_edge))
            .count();
        if isolated.len() > empty_loops {
            return Err(ValidationError::DanglingReference {
                what: crate::error::DanglingKind::UnreachedVertices {
                    count: isolated.len(),
                    first: isolated[0],
                    empty_loops,
                },
            });
        }
        // Shell-anchored counterpart (PK-966). A shell no face lies in
        // bounds nothing: an empty result must be an empty body, not a
        // solid wrapping a face-less shell (a line-contact
        // intersection served exactly that, χ-clean and `validate()`
        // clean).
        // A shell of wire edges or an acorn holds no face side.
        let bounded: popkern_math::hash::FastHashSet<_> = self
            .faces
            .values()
            .flat_map(|f| [f.back, f.front])
            .collect();
        if let Some(shell) = self.shells.iter().find_map(|(h, s)| {
            (!bounded.contains(&h) && s.wire_edges.is_empty() && s.acorn.is_none()).then_some(h)
        }) {
            return Err(ValidationError::DanglingReference {
                what: crate::error::DanglingKind::EmptyShell { shell },
            });
        }
        self.validate_wire_shells()
    }

    /// Run all validation checks and collect all errors.
    pub fn validate_all(&self) -> Vec<ValidationError> {
        // Every check, in order (`report/table.rs`): the structural
        // checks; the cell structure (PK-1103: rings hold every fin of
        // their edge in radial order, wedges lie in one shell, shells
        // are connected closed surfaces, regions are well formed); the
        // geometric checks, with the serving-boundary ones that
        // mid-pipeline states may fail transiently (winding honesty
        // PK-245, hole winding PK-923, pcurve presence PK-331, chart
        // period winding PK-792, pcurve consistency PK-819/820,
        // canonical forward PK-478, curve windows PK-906); check 9 in
        // its collect-all form (PK-235); precision; self-intersection
        // only when nothing earlier failed (broken topology gives false
        // crossings), region sense only when the body does not cross
        // itself (§5.9); and the Gregory fold check unconditionally (a
        // folded sub-patch often causes the other errors).
        self.check_profile(CheckProfile::Full).into_errors()
    }
}

#[cfg(test)]
#[path = "negative_controls_tests.rs"]
mod negative_controls_tests;
#[cfg(test)]
#[path = "mod_tests.rs"]
mod tests;
