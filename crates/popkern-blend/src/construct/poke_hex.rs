//! §5.3 — topology surgery to split a hexagonal blend
//! face into three quadrilateral sub-faces meeting at a new
//! central vertex.
//!
//! The fillet pipeline's `merge_corner_triangles` pass produces a
//! single hexagonal face at every multi-fillet vertex (3 fillet-
//! end arcs + 3 face-edge bridges). For mixed-radius corners we
//! want the three-quad decomposition (`build_three_quad_decomposition`)
//! geometry to land as three BRep faces — one quad per sub-patch,
//! sharing a new central vertex `C` and three spoke edges.
//!
//! ```text
//!           V1 --- arc0 --- V0
//!            \             /
//!      bridge0           bridge2
//!            \           /
//!             V2 - C - V5
//!            /     |     \
//!        arc1    spokes    arc2
//!          /       |         \
//!        V3 - bridge1 - V4
//! ```
//!
//! Algorithm (3 Euler operators):
//! 1. `mev(he[0], C)` — create central vertex with tab edge `V0↔C`.
//! 2. `mef(he_C_to_V0, he[2])` — split off Face B (V2, C, V0, V1).
//! 3. `mef(he_C_to_V2_in_A, he[4])` — split remaining hex into
//!    Face A (V0, C, V4, V5) and Face C (V2, V3, V4, C).
//!
//! Euler invariant: adds 1 vertex, 3 edges, 2 faces →
//! `ΔV − ΔE + ΔF = 0`, preserving the shell's Euler characteristic.
//!
//! Face-handle assignment (returned in the order that matches the
//! `ThreeQuadDecomposition::sub_patches` array):
//! * `face[0]` = Face B — covers arc 0 + bridge 0 (quad_α)
//! * `face[1]` = Face C — covers arc 1 + bridge 1 (quad_β)
//! * `face[2]` = Face A — covers arc 2 + bridge 2 (quad_γ)

use popkern_core::error::CoreError;
use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{
    BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle,
};

/// Result of [`poke_n_gon_face_into_n_quads`]: the `N` sub-face
/// handles in CCW order matching the input polygon's arc/bridge
/// pairs, plus the newly-created central vertex.
#[allow(dead_code)]
#[derive(Debug)]
pub(crate) struct HexPokeResult {
    /// The `N` sub-face handles in arc-index order:
    /// * `sub_faces[k]` covers arc `k` + bridge `k` for `k ∈ 0..N`.
    pub sub_faces: Vec<FaceHandle>,
    /// The newly-created central vertex where all `N` sub-faces meet.
    pub central_vertex: VertexHandle,
}

/// Split an N-gonal blend face into `N` quadrilateral sub-faces
/// sharing a new central vertex at `central_point`.
///
/// Accepts two input shapes on the outer loop:
///
/// 1. **`2N` half-edges** — alternating arc/bridge order, the
///    `R8 C1` N-gon boundary output produced when adjacent-fillet
///    bridges survive the kef/kev Euler ops as topologically-
///    distinct edges. Typical at `N ∈ {3, 4}` on cube / square-
///    pyramid corners.
///
/// 2. **`N` half-edges** — pure fillet-arc loop, no topological
///    bridges. Typical at `N ≥ 5` sharp-apex geometry where the
///    bridge region collapses into the arc edges during kef
///    merging (the `BlendBoundary` still carries 2N geometric
///    segments — arcs + bridge curves on the supporting faces —
///    but the BRep loop itself is N-gonal). Each arc is split at
///    its midpoint parameter (`t=0.5`) to synthesize the missing
///    bridge-endpoint vertices, producing an equivalent `2N`
///    loop before the main algorithm runs.
///
/// The returned sub-faces inherit the input face's surface
/// geometry — the caller is expected to overwrite each sub-face's
/// `surface` with the corresponding `RectangularGregory` from the
/// decomposition.
///
/// Algorithm (`N` Euler operators, after normalising to `2N`):
/// 1. `mev(he[0], C)` — create central vertex with tab edge `V0↔C`.
/// 2. For `i ∈ 1..N`: `mef(he_C_to_V_{2(i-1)}, he[2i])` — split off
///    the `i`-th quad. The `N-1`-th call leaves the final quad
///    (covering arc `N-1` + bridge `N-1`) as the remaining face.
///
/// Euler invariant: adds 1 vertex, `N` edges, `N-1` faces →
/// `ΔV − ΔE + ΔF = 0`, preserving the shell's Euler characteristic.
/// When the N-HE preprocessing runs, it additionally adds
/// `N` vertices and `N` edges via `split_edge` (each split:
/// +1 vertex, +1 edge, 0 faces → also Euler-neutral).
///
/// # Errors
///
/// Returns [`CoreError::PreconditionFailed`] if the face's outer
/// loop doesn't have either `N ∈ [3, 16]` half-edges or `2N` half-
/// edges (even, `N ≥ 3`), or any underlying Euler operator fails.
#[allow(dead_code)]
pub(crate) fn poke_n_gon_face_into_n_quads(
    brep: &mut BRep,
    face: FaceHandle,
    central_point: Point3,
) -> Result<HexPokeResult, CoreError> {
    poke_n_gon_face_into_n_quads_with_expected(brep, face, central_point, None)
}

pub(crate) fn poke_n_gon_face_into_expected_n_quads(
    brep: &mut BRep,
    face: FaceHandle,
    central_point: Point3,
    expected_n: usize,
) -> Result<HexPokeResult, CoreError> {
    poke_n_gon_face_into_n_quads_with_expected(brep, face, central_point, Some(expected_n))
}

fn poke_n_gon_face_into_n_quads_with_expected(
    brep: &mut BRep,
    face: FaceHandle,
    central_point: Point3,
    expected_n: Option<usize>,
) -> Result<HexPokeResult, CoreError> {
    let outer_loop = brep
        .faces
        .get(face)
        .ok_or_else(|| {
            CoreError::InvalidHandle(
                "face handle is invalid in poke_n_gon_face_into_n_quads".into(),
            )
        })?
        .outer_loop;

    // Initial walk to classify the input shape.
    let mut loop_hes = walk_outer_loop(brep, outer_loop)?;
    let initial_count = loop_hes.len();

    // Classify: 2N (existing path) vs N (normalise via split_edge).
    //
    // N-HE path now accepts `N ≥ 4` (was `≥ 5`).
    // Pyramid_uniform produces 4 outer half-edges (one per
    // slant-face apex-corner) because the cross-face kef pass's
    // `kef_cross_face_v_edges` collapses arc + bridge pairs on
    // each slant face into a single edge.  For N=3 (cube) the
    // bridges still survive so the count is 6; the 2N branch
    // catches that.
    let n = if let Some(expected) = expected_n {
        if initial_count == 2 * expected {
            expected
        } else if initial_count == expected && (3..=16).contains(&expected) {
            normalize_n_he_loop_to_2n(brep, outer_loop, &mut loop_hes, initial_count)?;
            expected
        } else {
            return Err(CoreError::PreconditionFailed(format!(
                "expected {expected} or {} half-edges for requested N, got {initial_count}",
                2 * expected
            )));
        }
    } else if initial_count >= 6 && initial_count.is_multiple_of(2) {
        initial_count / 2
    } else if (4..=16).contains(&initial_count) {
        normalize_n_he_loop_to_2n(brep, outer_loop, &mut loop_hes, initial_count)?;
        initial_count
    } else {
        return Err(CoreError::PreconditionFailed(format!(
            "expected 2N half-edges (even, N ≥ 3) or N half-edges (N ∈ [4, 16]), got {initial_count}"
        )));
    };

    // Euler-op 1: `mev(he[0], central_point)` — adds vertex C with
    // tab edge V_0 ↔ C spliced before `he[0]` in the loop.
    let v_at_he0 = brep
        .half_edges
        .get(loop_hes[0])
        .ok_or_else(|| CoreError::InvalidHandle("loop_hes[0] is stale".into()))?
        .origin;
    let pos_at_he0 = brep.vertices[v_at_he0].position;
    let mev_result = brep.mev(loop_hes[0], central_point)?;
    let central_vertex = mev_result.vertex;
    // Stage C2: author a placeholder straight-line edge curve from
    // the known endpoint positions so `validate_coherence` sees a
    // non-None curve. The cap surface authoring downstream rewrites
    // these with cap-derived curves; until then the line segment
    // satisfies L1 with a geometrically reasonable approximation.
    author_poke_edge_line_curve(brep, mev_result.edge, pos_at_he0, central_point);
    record_poke_pcurve_pending(brep, mev_result.half_edge, mev_result.half_edge_twin);
    // The half-edge from C pointing back toward V_0: this is the
    // seed for the first mef.
    let mut prev_he_from_c = mev_result.half_edge_twin;

    // Euler-op 2..N: `mef(he_C_to_V_{2(i-1)}, he[2i])` splits off
    // the i-th sub-face (i = 1..N-1). After each mef, the newly
    // produced `mef.half_edge` is the half-edge `C → V_{2i}` in the
    // remaining loop — seed for the next mef.
    let mut sub_faces: Vec<FaceHandle> = Vec::with_capacity(n);
    for i in 1..n {
        let v_at_he2i = brep
            .half_edges
            .get(loop_hes[2 * i])
            .ok_or_else(|| CoreError::InvalidHandle("loop_hes[2*i] is stale".into()))?
            .origin;
        let pos_at_he2i = brep.vertices[v_at_he2i].position;
        let mef_result = brep.mef(prev_he_from_c, loop_hes[2 * i])?;
        author_poke_edge_line_curve(brep, mef_result.edge, central_point, pos_at_he2i);
        record_poke_pcurve_pending(brep, mef_result.half_edge, mef_result.half_edge_twin);
        sub_faces.push(mef_result.face);
        prev_he_from_c = mef_result.half_edge;
    }
    // The original `face` handle is now the final sub-face (covers
    // arc `N-1` + bridge `N-1`).
    sub_faces.push(face);

    // Re-order so `sub_faces[k]` covers arc `k` + bridge `k`. The
    // above construction produces:
    //   sub_faces[0] = Face after mef1 (covers arc 0 + bridge 0)
    //   sub_faces[1] = Face after mef2 (covers arc 1 + bridge 1)
    //   ...
    //   sub_faces[N-2] = Face after mef_{N-1} (covers arc N-2 + bridge N-2)
    //   sub_faces[N-1] = original `face` (covers arc N-1 + bridge N-1)
    // — which is already the correct arc-index order.

    Ok(HexPokeResult {
        sub_faces,
        central_vertex,
    })
}

/// Stage C2: write a straight-line placeholder edge curve so the
/// MEV/MEF inserts above leave a non-None curve on the new edge.
/// The downstream cap-surface authoring overrides this with the
/// cap-derived curve once the cap surface is bonded. If the
/// endpoints coincide (degenerate input), record a pending marker
/// instead so the obligation remains visible.
fn author_poke_edge_line_curve(
    brep: &mut BRep,
    edge: popkern_core::topology::EdgeHandle,
    start: Point3,
    end: Point3,
) {
    use popkern_core::geometry::curve::CurveOnEdge;
    use popkern_core::topology::coherence::PendingCoherenceMarker;
    let tol = Tolerance::default().linear().max(1.0e-12);
    match CurveOnEdge::line_segment(start, end, tol) {
        Some(curve) => {
            brep.set_edge_curve(edge, Some(curve));
            brep.clear_pending_authoring_for_edge(edge);
        }
        None => brep.record_pending_authoring(PendingCoherenceMarker::EdgeCurvePending {
            edge,
            owner_operator: "poke_n_gon_face_into_n_quads",
        }),
    }
}

/// Stage C2: poke_hex creates half-edges before the cap surface is
/// bonded, so a parametric pcurve cannot be computed at MEV/MEF
/// time. Record `HalfEdgePcurvePending` markers so the cap-surface
/// authoring downstream knows it owns the pcurve obligation, and
/// `validate_coherence` does not raise L3 violations against
/// half-edges that are legitimately mid-construction.
fn record_poke_pcurve_pending(brep: &mut BRep, half_edge: HalfEdgeHandle, twin: HalfEdgeHandle) {
    use popkern_core::topology::coherence::PendingCoherenceMarker;
    brep.record_pending_authoring(PendingCoherenceMarker::HalfEdgePcurvePending {
        half_edge,
        owner_operator: "poke_n_gon_face_into_n_quads",
    });
    brep.record_pending_authoring(PendingCoherenceMarker::HalfEdgePcurvePending {
        half_edge: twin,
        owner_operator: "poke_n_gon_face_into_n_quads",
    });
}

fn normalize_n_he_loop_to_2n(
    brep: &mut BRep,
    outer_loop: LoopHandle,
    loop_hes: &mut Vec<HalfEdgeHandle>,
    initial_count: usize,
) -> Result<(), CoreError> {
    // N-HE input at N ≥ 4. Split each arc at `t=0.5` to reach
    // 2N; the synthetic midpoint vertices become the "corner"
    // vertices where bridge endpoints would have existed in the
    // 2N shape.
    let edges: Vec<EdgeHandle> = loop_hes
        .iter()
        .map(|he| brep.half_edges[*he].edge)
        .collect();
    for edge in edges {
        brep.split_edge(edge, 0.5)?;
    }
    *loop_hes = walk_outer_loop(brep, outer_loop)?;
    if loop_hes.len() != 2 * initial_count {
        return Err(CoreError::PreconditionFailed(format!(
            "N-HE -> 2N split expected {} half-edges, got {}",
            2 * initial_count,
            loop_hes.len()
        )));
    }
    Ok(())
}

/// Back-compat wrapper: N=3 specialization of
/// [`poke_n_gon_face_into_n_quads`].
#[allow(dead_code)]
pub(crate) fn poke_hex_face_into_three_quads(
    brep: &mut BRep,
    face: FaceHandle,
    central_point: Point3,
) -> Result<HexPokeResult, CoreError> {
    let res = poke_n_gon_face_into_n_quads(brep, face, central_point)?;
    if res.sub_faces.len() != 3 {
        return Err(CoreError::PreconditionFailed(format!(
            "poke_hex: expected 3 sub-faces, got {}",
            res.sub_faces.len()
        )));
    }
    Ok(res)
}

/// Check whether a face's outer loop has a half-edge count
/// compatible with [`poke_n_gon_face_into_n_quads`].
///
/// Accepts `2 * n_sides` (classical arc/bridge alternating loop)
/// at all valences; additionally accepts `n_sides` (pure-arc loop,
/// sharp-apex case — `split_edge` normalises to 2N internally)
/// when `n_sides ≥ 5`, or when `n_sides == 4` and `accept_n4_he`
/// is true (the collapsed-projection fallback work pyramid_uniform path under sphere-fit
/// substitution). At `N == 3` only the 2N form is accepted —
/// bridges are expected to survive on cube-like geometries.
#[allow(dead_code)]
pub(crate) fn face_has_2n_outer_half_edges_with(
    brep: &BRep,
    face: FaceHandle,
    n_sides: usize,
    accept_n4_he: bool,
) -> bool {
    face_has_2n_outer_half_edges_with_n3(brep, face, n_sides, accept_n4_he, false)
}

/// As [`face_has_2n_outer_half_edges_with`], additionally accepting
/// the pure N-half-edge loop at `N == 3` when the caller opts in
/// (PK-222). Conic / variable-profile cube corners collapse their
/// arc+bridge pairs during the cross-face kef pass exactly like the N >= 4 classes,
/// so the physical loop carries 3 half-edges and the 2N demand is
/// unsatisfiable — `split_edge` normalises to 2N internally, and the
/// downstream three-quad acceptance gate remains the transactional
/// arbiter of whether the dispatch result ships.
pub(crate) fn face_has_2n_outer_half_edges_with_n3(
    brep: &BRep,
    face: FaceHandle,
    n_sides: usize,
    accept_n4_he: bool,
    accept_n3_he: bool,
) -> bool {
    let Some(face_data) = brep.faces.get(face) else {
        return false;
    };
    let Some(loop_data) = brep.loops.get(face_data.outer_loop) else {
        return false;
    };
    let start = loop_data.half_edge;
    if !brep.half_edges.contains_key(start) {
        return false;
    }
    let cap = (4 * n_sides + 4).max(12);
    let mut cursor = start;
    for n in 1..=cap {
        cursor = brep.half_edges[cursor].next;
        if cursor == start {
            // N-HE acceptance: `n_sides >= 5` always, plus N=4 only
            // when the caller opts in (sphere-fit substitution
            // succeeded — pyramid_uniform's commercial-grade path).
            // Without `accept_n4_he`, N=4 stays on the 2N-only
            // path so pyramid4 validation-sweep fixtures keep their
            // pre-Phase-6c-E behavior.
            let accepts_n_he =
                (n_sides >= 5 || (n_sides == 4 && accept_n4_he) || (n_sides == 3 && accept_n3_he))
                    && n == n_sides;
            return n == 2 * n_sides || accepts_n_he;
        }
    }
    false
}

/// Backwards-compatible wrapper: existing callers (validation sweep,
/// non-sphere-fit paths) get the pre-Phase-6c-E gate where N=4 is
/// only accepted in the 2N form.
#[allow(dead_code)]
pub(crate) fn face_has_2n_outer_half_edges(brep: &BRep, face: FaceHandle, n_sides: usize) -> bool {
    face_has_2n_outer_half_edges_with(brep, face, n_sides, false)
}

/// Walk a face's outer loop and collect its half-edges.
/// Capped at 64 entries to guard against malformed loops.
fn walk_outer_loop(
    brep: &BRep,
    outer_loop: popkern_core::topology::LoopHandle,
) -> Result<Vec<HalfEdgeHandle>, CoreError> {
    let loop_data = brep
        .loops
        .get(outer_loop)
        .ok_or_else(|| CoreError::InvalidHandle("outer loop handle is invalid".into()))?;
    let start_he = loop_data.half_edge;
    let mut hes = Vec::with_capacity(12);
    let mut cursor = start_he;
    for _ in 0..64 {
        hes.push(cursor);
        cursor = brep.half_edges[cursor].next;
        if cursor == start_he {
            return Ok(hes);
        }
    }
    Err(CoreError::PreconditionFailed(
        "outer loop did not terminate within 64 steps".into(),
    ))
}

#[cfg(test)]
#[path = "poke_hex_tests.rs"]
mod tests;
