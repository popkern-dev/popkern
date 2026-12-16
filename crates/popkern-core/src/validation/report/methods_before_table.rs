//! The four validation methods as they were before the check table
//! (popkern main `99df4d56`), kept for the equivalence test: each new
//! method must return exactly what its old body returns.

use crate::error::ValidationError;
use crate::topology::BRep;

pub(super) fn validate(brep: &BRep) -> Result<(), ValidationError> {
    // Structural checks (1-6). Euler–Poincaré is the GENUS-AWARE
    // form: solids with through-holes (a bored plate, a torus)
    // are legitimate kernel outputs — the strict genus-0 form
    // rejected the kernel's own torus constructor. Contexts that
    // require sphere-like topology call
    // `validate_euler_poincare()` directly.
    brep.validate_euler_poincare_any_genus()?;
    brep.validate_half_edge_pairing()?;
    brep.validate_half_edge_cycles()?;
    brep.validate_loop_junctions()?;
    brep.validate_vertex_consistency()?;
    brep.validate_manifold_edges()?;
    brep.validate_vertex_valence()?;
    // Geometric checks (7-10). Check 9 (curve-surface) is NOT
    // in the fast path: pipelines carry transient curve lies
    // mid-rewrite that later stages repair (kve-chi-contract
    // analogue) and acceptance ladders gate on this method;
    // serving boundaries (Part ops, validate_all) arm it.
    brep.validate_face_orientation()?;
    let ends = brep.edge_curve_endpoints();
    brep.validate_loop_closure_with(&ends)?;
    brep.validate_watertight_with(&ends)?;
    // Precision checks (11)
    brep.validate_precision_fast()?;
    // Note: validate_self_intersection is intentionally excluded from
    // the fast validation path. It is O(n²) in face count, involves
    // surface-surface intersection solving, and should only be used
    // in thorough validation (validate_all). Builders and operators
    // use this method for quick correctness checks.
    Ok(())
}

pub(super) fn validate_collect_fast(brep: &BRep) -> Vec<ValidationError> {
    let mut errors = brep.validate_collect_structural();
    if let Err(e) = brep.validate_gregory_self_intersection() {
        errors.push(e);
    }
    errors
}

pub(super) fn validate_collect_structural(brep: &BRep) -> Vec<ValidationError> {
    let mut errors = Vec::new();
    if let Err(e) = brep.validate_euler_poincare_any_genus() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_half_edge_pairing() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_half_edge_cycles() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_loop_junctions() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_vertex_consistency() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_manifold_edges() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_vertex_valence() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_face_orientation() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_loop_closure() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_watertight() {
        errors.push(e);
    }
    errors.extend(brep.validate_precision_thorough());
    errors
}

pub(super) fn validate_all(brep: &BRep) -> Vec<ValidationError> {
    let mut errors = Vec::new();

    // Structural checks (1-6; genus-aware Euler, see validate())
    if let Err(e) = brep.validate_euler_poincare_any_genus() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_topology_references() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_half_edge_pairing() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_half_edge_cycles() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_loop_junctions() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_vertex_consistency() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_manifold_edges() {
        errors.push(e);
    }
    if let Err(e) = brep.validate_vertex_valence() {
        errors.push(e);
    }
    // The cell structure (PK-1103): rings hold every fin of their
    // edge in radial order, wedges lie in one shell, shells are connected closed
    // surfaces, regions are well formed.
    errors.extend(brep.validate_ring_membership_all());
    errors.extend(brep.validate_ring_order_all());
    errors.extend(brep.validate_wedges_all());
    errors.extend(brep.validate_shell_cells_all());
    errors.extend(brep.validate_regions_all());
    errors.extend(brep.validate_vertex_loops_all());
    // Geometric checks (7-10)
    if let Err(e) = brep.validate_face_orientation() {
        errors.push(e);
    }
    // Check 7's deferred half, armed at the serving boundary
    // (PK-245): the stored orientation flag must agree with the
    // measured outer-loop winding on every determinate face.
    // Mid-pipeline states may carry transient dishonesty that
    // operator tails reconcile, so this is validate_all-only.
    errors.extend(brep.validate_winding_honesty_all());
    // Holes wind against the outer loop (PK-923): the audit above
    // reads outer loops only.
    errors.extend(brep.validate_inner_loop_winding_all());
    // Pcurve presence (PK-331): a face with surface geometry but
    // pcurve-less loop half-edges is trim-unreadable — the winding
    // audit above defers to its tangency witness and the mesher
    // falls back to untrimmed grids. Serving-boundary only:
    // mid-pipeline states clear pcurves for re-authoring.
    errors.extend(brep.validate_pcurve_presence_all());
    // A face's loops must bound a region of a periodic chart
    // (PK-792): a net period winding is an edge run the long way.
    errors.extend(brep.validate_loop_period_winding_among(&brep.faces.keys().collect::<Vec<_>>()));
    // Pcurves must run along their edges (PK-819/820): check 9
    // measures edge-to-surface only.
    errors.extend(brep.validate_pcurve_consistency_all());
    // Closed edges: twin pcurves must oppose, the canonical side
    // running the curve forward (PK-478; a bored tube's start-cap
    // hole ran with its outer loop, PK-819).
    errors.extend(brep.validate_canonical_forward_all());
    // Arc/Ellipse windows inside their declared spans (PK-906).
    errors.extend(brep.validate_curve_window_all());
    if let Err(e) = brep.validate_loop_closure() {
        errors.push(e);
    }
    // Check 9 uses the collect-all form (PK-235): the early-exit
    // form reported one error carrying the FIRST deviation found,
    // so a model with a dozen broken edges looked like one mild
    // defect (saddle fixture: reported 4.685e-4, true worst
    // ~1.3e-1).
    errors.extend(brep.validate_curve_surface_all());
    if let Err(e) = brep.validate_watertight() {
        errors.push(e);
    }
    // Precision checks (11)
    errors.extend(brep.validate_precision_thorough());
    // Geometric check 12: self-intersection (most expensive — run last,
    // and only when there are no structural errors to avoid false reports
    // from broken topology).
    let crossing = if errors.is_empty() {
        brep.validate_self_intersection().err()
    } else {
        None
    };
    // A solid region's faces point out of its material (§5.9). A
    // body crossing itself has no inside to judge them by: its
    // crossing is the finding.
    match crossing {
        Some(e) => errors.push(e),
        None => errors.extend(brep.validate_region_sense_all()),
    }
    // §5.3 item #10 — within-face Gregory self-intersection check.
    // Fast (O(face count) with bounded per-face work); run
    // unconditionally on Gregory-carrying BReps even when other
    // errors are present, because a folded Gregory sub-patch often
    // CAUSES the downstream manifold / intersection errors.
    if let Err(e) = brep.validate_gregory_self_intersection() {
        errors.push(e);
    }

    errors
}
