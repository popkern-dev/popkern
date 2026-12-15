//! Geometric and topological validation for BRep models.

pub mod bvh;
mod cells;
mod closure;

pub use closure::NonManifoldEdgeReport;
mod curve_surface;
mod euler_poincare;
mod half_edge_checks;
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
mod vertex_loops;
mod wire_shells;
pub use self_intersection_trim::InteriorOverlapSample;
mod canonical_forward;
mod canonical_forward_arbitration;
mod curve_window;
mod inner_loop_winding;
mod loop_period_winding;
mod pcurve_consistency;
mod pcurve_presence;
mod winding_honesty;
mod winding_honesty_among;
mod winding_seam_foot;
mod winding_singular_witness;

pub use canonical_forward::{CanonicalForwardState, CanonicalForwardVerdict};
pub use winding_honesty::FaceWindingHonesty;

use crate::error::ValidationError;
use crate::topology::BRep;

impl BRep {
    /// Run all validation checks (structural + geometric). Returns on the first failure.
    pub fn validate(&self) -> Result<(), ValidationError> {
        // Structural checks (1-6). Euler–Poincaré is the GENUS-AWARE
        // form: solids with through-holes (a bored plate, a torus)
        // are legitimate kernel outputs — the strict genus-0 form
        // rejected the kernel's own torus constructor. Contexts that
        // require sphere-like topology call
        // `validate_euler_poincare()` directly.
        self.validate_euler_poincare_any_genus()?;
        self.validate_half_edge_pairing()?;
        self.validate_half_edge_cycles()?;
        self.validate_loop_junctions()?;
        self.validate_vertex_consistency()?;
        self.validate_manifold_edges()?;
        self.validate_vertex_valence()?;
        // Geometric checks (7-10). Check 9 (curve-surface) is NOT
        // in the fast path: pipelines carry transient curve lies
        // mid-rewrite that later stages repair (kve-chi-contract
        // analogue) and acceptance ladders gate on this method;
        // serving boundaries (Part ops, validate_all) arm it.
        self.validate_face_orientation()?;
        let ends = self.edge_curve_endpoints();
        self.validate_loop_closure_with(&ends)?;
        self.validate_watertight_with(&ends)?;
        // Precision checks (11)
        self.validate_precision_fast()?;
        // Note: validate_self_intersection is intentionally excluded from
        // the fast validation path. It is O(n²) in face count, involves
        // surface-surface intersection solving, and should only be used
        // in thorough validation (validate_all). Builders and operators
        // use this method for quick correctness checks.
        Ok(())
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
        let mut errors = self.validate_collect_structural();
        if let Err(e) = self.validate_gregory_self_intersection() {
            errors.push(e);
        }
        errors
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
        let mut errors = Vec::new();
        if let Err(e) = self.validate_euler_poincare_any_genus() {
            errors.push(e);
        }
        if let Err(e) = self.validate_half_edge_pairing() {
            errors.push(e);
        }
        if let Err(e) = self.validate_half_edge_cycles() {
            errors.push(e);
        }
        if let Err(e) = self.validate_loop_junctions() {
            errors.push(e);
        }
        if let Err(e) = self.validate_vertex_consistency() {
            errors.push(e);
        }
        if let Err(e) = self.validate_manifold_edges() {
            errors.push(e);
        }
        if let Err(e) = self.validate_vertex_valence() {
            errors.push(e);
        }
        if let Err(e) = self.validate_face_orientation() {
            errors.push(e);
        }
        if let Err(e) = self.validate_loop_closure() {
            errors.push(e);
        }
        if let Err(e) = self.validate_watertight() {
            errors.push(e);
        }
        errors.extend(self.validate_precision_thorough());
        errors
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
                    what: format!("half-edge {heh:?} references missing loop {:?}", he.loop_),
                });
            };
            if !self.faces.contains_key(l.face) {
                return Err(ValidationError::DanglingReference {
                    what: format!(
                        "half-edge {heh:?} walks loop {:?} whose face {:?} is missing",
                        he.loop_, l.face
                    ),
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
                what: format!(
                    "{} vertex(es) no half-edge leaves (first {:?}) against {empty_loops} empty loop(s)",
                    isolated.len(),
                    isolated[0]
                ),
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
                what: format!("shell {shell:?} contains no face"),
            });
        }
        self.validate_wire_shells()
    }

    /// Run all validation checks and collect all errors.
    pub fn validate_all(&self) -> Vec<ValidationError> {
        let mut errors = Vec::new();

        // Structural checks (1-6; genus-aware Euler, see validate())
        if let Err(e) = self.validate_euler_poincare_any_genus() {
            errors.push(e);
        }
        if let Err(e) = self.validate_topology_references() {
            errors.push(e);
        }
        if let Err(e) = self.validate_half_edge_pairing() {
            errors.push(e);
        }
        if let Err(e) = self.validate_half_edge_cycles() {
            errors.push(e);
        }
        if let Err(e) = self.validate_loop_junctions() {
            errors.push(e);
        }
        if let Err(e) = self.validate_vertex_consistency() {
            errors.push(e);
        }
        if let Err(e) = self.validate_manifold_edges() {
            errors.push(e);
        }
        if let Err(e) = self.validate_vertex_valence() {
            errors.push(e);
        }
        // The cell structure (PK-1103): rings hold every fin of their
        // edge in radial order, wedges lie in one shell, shells are connected closed
        // surfaces, regions are well formed.
        errors.extend(self.validate_ring_membership_all());
        errors.extend(self.validate_ring_order_all());
        errors.extend(self.validate_wedges_all());
        errors.extend(self.validate_shell_cells_all());
        errors.extend(self.validate_regions_all());
        errors.extend(self.validate_vertex_loops_all());
        // Geometric checks (7-10)
        if let Err(e) = self.validate_face_orientation() {
            errors.push(e);
        }
        // Check 7's deferred half, armed at the serving boundary
        // (PK-245): the stored orientation flag must agree with the
        // measured outer-loop winding on every determinate face.
        // Mid-pipeline states may carry transient dishonesty that
        // operator tails reconcile, so this is validate_all-only.
        errors.extend(self.validate_winding_honesty_all());
        // Holes wind against the outer loop (PK-923): the audit above
        // reads outer loops only.
        errors.extend(self.validate_inner_loop_winding_all());
        // Pcurve presence (PK-331): a face with surface geometry but
        // pcurve-less loop half-edges is trim-unreadable — the winding
        // audit above defers to its tangency witness and the mesher
        // falls back to untrimmed grids. Serving-boundary only:
        // mid-pipeline states clear pcurves for re-authoring.
        errors.extend(self.validate_pcurve_presence_all());
        // A face's loops must bound a region of a periodic chart
        // (PK-792): a net period winding is an edge run the long way.
        errors.extend(self.validate_loop_period_winding_all());
        // Pcurves must run along their edges (PK-819/820): check 9
        // measures edge-to-surface only.
        errors.extend(self.validate_pcurve_consistency_all());
        // Closed edges: twin pcurves must oppose, the canonical side
        // running the curve forward (PK-478; a bored tube's start-cap
        // hole ran with its outer loop, PK-819).
        errors.extend(self.validate_canonical_forward_all());
        // Arc/Ellipse windows inside their declared spans (PK-906).
        errors.extend(self.validate_curve_window_all());
        if let Err(e) = self.validate_loop_closure() {
            errors.push(e);
        }
        // Check 9 uses the collect-all form (PK-235): the early-exit
        // form reported one error carrying the FIRST deviation found,
        // so a model with a dozen broken edges looked like one mild
        // defect (saddle fixture: reported 4.685e-4, true worst
        // ~1.3e-1).
        errors.extend(self.validate_curve_surface_all());
        if let Err(e) = self.validate_watertight() {
            errors.push(e);
        }
        // Precision checks (11)
        errors.extend(self.validate_precision_thorough());
        // Geometric check 12: self-intersection (most expensive — run last,
        // and only when there are no structural errors to avoid false reports
        // from broken topology).
        let crossing = if errors.is_empty() {
            self.validate_self_intersection().err()
        } else {
            None
        };
        // A solid region's faces point out of its material (§5.9). A
        // body crossing itself has no inside to judge them by: its
        // crossing is the finding.
        match crossing {
            Some(e) => errors.push(e),
            None => errors.extend(self.validate_region_sense_all()),
        }
        // §5.3 item #10 — within-face Gregory self-intersection check.
        // Fast (O(face count) with bounded per-face work); run
        // unconditionally on Gregory-carrying BReps even when other
        // errors are present, because a folded Gregory sub-patch often
        // CAUSES the downstream manifold / intersection errors.
        if let Err(e) = self.validate_gregory_self_intersection() {
            errors.push(e);
        }

        errors
    }
}

#[cfg(test)]
#[path = "negative_controls_tests.rs"]
mod negative_controls_tests;
#[cfg(test)]
#[path = "mod_tests.rs"]
mod tests;
