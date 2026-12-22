//! Fillet end runoff onto planar end faces.
//!
//! A G² sweep is built perpendicular to its spine, so at an edge end
//! where the filleted edge meets an end face at a non-right angle the
//! sweep overshoots past that face's plane (measured on the pentagon:
//! the strip's end border dips 0.012–0.028 below the base). The strip
//! face's boundary meanwhile still runs through the sharp end-corner
//! vertex along the end face's edges, so the rendered strip curls
//! under the floor and the floor's corner pokes out past the fillet.
//!
//! The classical treatment is END RUNOFF: trim the fillet at its
//! intersection curve with the end face, and cut the end face's sharp
//! corner back to the same curve. The runoff curve's endpoints are the
//! trim-crossing anchors (where the contact lines meet the end face),
//! so the surgery is local: one mef across the strip along the runoff
//! curve, then the corner sliver (whose surface region lies in the end
//! face's plane) is merged into the end face.
//!
//! Invariants: Euler-operator-only surgery, snapshot rollback per
//! corner, `validate()`-checked by the caller's pipeline gates. The
//! pass declines (with a recorded reason) for non-planar end faces or
//! when no overshoot is detected — perpendicular ends (cube fixtures)
//! are untouched by construction.

use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::{Point3, SurfaceGeometry, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle, VertexHandle};
use popkern_math::PortableMath;

/// One applied runoff, for diagnostics.
#[derive(Debug)]
pub(super) struct EndRunoffOutcome {
    /// Strip face that was trimmed.
    pub strip_face: FaceHandle,
    /// End face whose corner was absorbed.
    pub end_face: FaceHandle,
    /// Worst overshoot depth that triggered the runoff.
    pub overshoot: f64,
    /// Why the surgery was rolled back, when it failed.
    pub error: Option<String>,
}

/// Apply end runoff to every fillet strip corner that overshoots a
/// planar end face. Returns the applied outcomes; declines are
/// silent per-corner (no overshoot means nothing to do).
pub(super) fn apply_fillet_end_runoff(
    brep: &mut BRep,
    setback_blend_present: bool,
) -> Vec<EndRunoffOutcome> {
    let mut outcomes = Vec::new();
    // Corners whose surgery failed: skipped on rescans so one bad
    // corner can't wedge the pass or hide the others. Each failure
    // rolls back to its own snapshot and is reported as an outcome
    // with the error recorded.
    let mut failed: Vec<VertexHandle> = Vec::new();
    while let Some(candidate) = find_runoff_candidate(brep, &failed, setback_blend_present) {
        let snapshot = brep.clone();
        match runoff_one_corner(brep, &candidate) {
            Ok(()) => outcomes.push(EndRunoffOutcome {
                strip_face: candidate.strip_face,
                end_face: candidate.end_face,
                overshoot: candidate.overshoot,
                error: None,
            }),
            Err(e) => {
                *brep = snapshot;
                failed.push(candidate.corner);
                outcomes.push(EndRunoffOutcome {
                    strip_face: candidate.strip_face,
                    end_face: candidate.end_face,
                    overshoot: candidate.overshoot,
                    error: Some(e),
                });
            }
        }
        if outcomes.len() > 64 {
            break;
        }
    }
    outcomes
}

struct RunoffCandidate {
    strip_face: FaceHandle,
    end_face: FaceHandle,
    corner: VertexHandle,
    /// Loop neighbors of `corner` within the strip loop (anchor
    /// vertices on the contact lines).
    anchor_prev: VertexHandle,
    anchor_next: VertexHandle,
    plane_origin: Point3,
    plane_normal: Vec3,
    overshoot: f64,
}

/// Parameter box of a face on its surface, branch-aware for analytic
/// cylinders: vertex angles are unwrapped to the minimal covering arc
/// (the generic vertex projection can land angles in different period
/// branches, inflating the box to the full circle — a runoff curve
/// marched over that box winds the whole cylinder as an ellipse).
fn face_parameter_box(
    brep: &BRep,
    face: FaceHandle,
    surface: &SurfaceGeometry,
) -> ((f64, f64), (f64, f64)) {
    let positions = brep.face_outer_loop_positions(face);
    if let SurfaceGeometry::Cylinder { origin, axis, .. } = surface {
        let (perp1, perp2) = popkern_core::geometry::analytic_surfaces::orthonormal_basis(*axis);
        let mut us: Vec<f64> = Vec::with_capacity(positions.len());
        let mut v0 = f64::INFINITY;
        let mut v1 = f64::NEG_INFINITY;
        for p in &positions {
            let d = *p - *origin;
            us.push(d.dot(&perp2).patan2(d.dot(&perp1)));
            let v = d.dot(axis);
            v0 = v0.min(v);
            v1 = v1.max(v);
        }
        // Unwrap all angles to the branch nearest the first one.
        let base = us.first().copied().unwrap_or(0.0);
        let tau = std::f64::consts::TAU;
        let mut u0 = f64::INFINITY;
        let mut u1 = f64::NEG_INFINITY;
        for u in &us {
            let mut w = *u;
            while w - base > 0.5 * tau {
                w -= tau;
            }
            while w - base < -0.5 * tau {
                w += tau;
            }
            u0 = u0.min(w);
            u1 = u1.max(w);
        }
        ((u0, u1), (v0, v1))
    } else {
        popkern_core::geometry::uv_projection::tight_bounded_parameter_range(&positions, surface)
    }
}

/// Find one strip corner whose sweep overshoots a planar end face.
fn find_runoff_candidate(
    brep: &BRep,
    skip: &[VertexHandle],
    setback_blend_present: bool,
) -> Option<RunoffCandidate> {
    for (fh, face) in brep.faces.iter() {
        // NURBS sweeps always (shipped behavior). Cylinder strips
        // (the G1 analytic path) overshoot non-perpendicular end
        // faces identically but join only when a setback vertex
        // blend landed in this result: plain open cylinder fillets
        // keep their pre-arc end shape because the in-place modify
        // machinery cannot reproduce topology edits and must stay
        // equivalent to remove-recreate (PK-097 the consumed-merge stage).
        let kind = face.surface.as_ref().map(|s| &s.geometry);
        let is_nurbs = matches!(kind, Some(SurfaceGeometry::Nurbs(_)));
        let is_cyl = matches!(kind, Some(SurfaceGeometry::Cylinder { .. }));
        if !(is_nurbs || (is_cyl && setback_blend_present)) {
            continue;
        }
        let Some(surface) = face.surface.as_ref().map(|s| &s.geometry) else {
            continue;
        };
        let loop_ = face.outer_loop;
        let start = brep.loops.get(loop_)?.half_edge;
        let mut he = start;
        for _ in 0..10_000 {
            let data = &brep.half_edges[he];
            let next = data.next;
            let he_out = next; // corner → anchor_next
            let corner = brep.half_edges[next].origin;
            let anchor_prev = data.origin;
            let anchor_next = brep.half_edges[brep.half_edges[next].next].origin;
            // Both edges around `corner` must be shared with the SAME
            // plane face (the end face).
            let f_in = face_across(brep, he);
            let f_out = face_across(brep, he_out);
            he = next;
            let (Some(f_end), Some(f_end2)) = (f_in, f_out) else {
                continue;
            };
            if f_end != f_end2 || f_end == fh {
                continue;
            }
            let Some(SurfaceGeometry::Plane { origin, normal, .. }) = brep
                .faces
                .get(f_end)
                .and_then(|f| f.surface.as_ref())
                .map(|s| &s.geometry)
            else {
                continue;
            };
            let (origin, normal) = (*origin, *normal);
            // Parameter box: analytic surfaces (cylinder) have
            // non-[0,1] native ranges — bound them from the face's
            // own vertices (documented convention: never pass raw
            // parameter_range() for analytic surfaces).
            let ((u0, u1), (v0, v1)) = face_parameter_box(brep, fh, surface);
            // Overshoot test: the sweep's near-corner border must
            // cross the end plane. Sample the border iso nearest the
            // corner (whichever u-box side is closer).
            let pc = brep.vertices[corner].position;
            let v_mid = 0.5 * (v0 + v1);
            let u_iso = if surface.point_at(u0, v_mid).distance_to(&pc)
                < surface.point_at(u1, v_mid).distance_to(&pc)
            {
                u0
            } else {
                u1
            };
            let signed = |p: Point3| (p - origin).dot(&normal) / normal.length();
            // Sign-convention-free overshoot test: the strip's
            // mid-surface is on the material side of the end plane;
            // any end-border point on the OPPOSITE side is overshoot
            // (the whole border may lie beyond the plane, so a
            // sign-change-on-the-border test misses it).
            let mid_sign = signed(surface.point_at(0.5 * (u0 + u1), v_mid)).signum();
            let overshoot = (0..=16)
                .map(|i| signed(surface.point_at(u_iso, v0 + (v1 - v0) * i as f64 / 16.0)))
                .filter(|d| d.signum() != mid_sign)
                .map(f64::abs)
                .fold(0.0_f64, f64::max);
            if overshoot > 1.0e-6 && !skip.contains(&corner) {
                return Some(RunoffCandidate {
                    strip_face: fh,
                    end_face: f_end,
                    corner,
                    anchor_prev,
                    anchor_next,
                    plane_origin: origin,
                    plane_normal: normal,
                    overshoot,
                });
            }
            if he == start {
                break;
            }
        }
    }
    None
}

/// Face on the other side of a half-edge.
fn face_across(brep: &BRep, he: HalfEdgeHandle) -> Option<FaceHandle> {
    let twin = brep.half_edges.get(he)?.mate()?;
    let loop_ = brep.half_edges.get(twin)?.loop_;
    Some(brep.loops.get(loop_)?.face)
}

/// Trim one strip corner at the end face's plane and absorb the
/// corner sliver into the end face.
fn runoff_one_corner(brep: &mut BRep, cand: &RunoffCandidate) -> Result<(), String> {
    let surface = brep
        .faces
        .get(cand.strip_face)
        .and_then(|f| f.surface.as_ref())
        .map(|s| s.geometry.clone())
        .ok_or("strip lost surface")?;
    let p_prev = brep.vertices[cand.anchor_prev].position;
    let p_next = brep.vertices[cand.anchor_next].position;

    // Runoff curve: march across the sweep between the two anchors,
    // finding the plane crossing per station by bisection in the
    // other parameter. Anchor UVs come from point inversion.
    use popkern_core::geometry::uv_projection::project_point_to_uv;
    let ((bu0, bu1), (bv0, bv1)) = face_parameter_box(brep, cand.strip_face, &surface);
    // Anchor UVs: analytic branch-consistent inversion for cylinders
    // (project into the SAME unwrapped branch as the box), generic
    // projection otherwise.
    let invert = |p: &Point3| -> Option<(f64, f64)> {
        if let SurfaceGeometry::Cylinder { origin, axis, .. } = &surface {
            let (perp1, perp2) =
                popkern_core::geometry::analytic_surfaces::orthonormal_basis(*axis);
            let d = *p - *origin;
            let mut u = d.dot(&perp2).patan2(d.dot(&perp1));
            let mid = 0.5 * (bu0 + bu1);
            let tau = std::f64::consts::TAU;
            while u - mid > 0.5 * tau {
                u -= tau;
            }
            while u - mid < -0.5 * tau {
                u += tau;
            }
            Some((u, d.dot(axis)))
        } else {
            project_point_to_uv(&surface, p)
        }
    };
    let (ua, va) = invert(&p_prev).ok_or("anchor_prev inversion")?;
    let (ub, vb) = invert(&p_next).ok_or("anchor_next inversion")?;
    if popkern_core::trace::trace_enabled("runoff") {
        eprintln!(
            "  [runoff] strip {:?} corner {:?} overshoot {:.3e} box u[{bu0:.4},{bu1:.4}] v[{bv0:.4},{bv1:.4}] anchors uv ({ua:.4},{va:.4})->({ub:.4},{vb:.4}) du {:.4}",
            cand.strip_face,
            cand.corner,
            cand.overshoot,
            (ub - ua).abs()
        );
    }
    // PK-518: a cubic interpolant of exact crossings, refined until
    // its measured deviation is within a tenth of the linear
    // tolerance (see `end_runoff_curve`).
    let crossing = super::end_runoff_curve::RunoffCrossing {
        surface: &surface,
        plane_origin: cand.plane_origin,
        plane_normal: cand.plane_normal,
        anchors: ((ua, va), (ub, vb)),
        parameter_box: ((bu0, bu1), (bv0, bv1)),
    };
    let linear = Tolerance::default().linear();
    let (runoff, deviation) =
        super::end_runoff_curve::build_runoff_curve(&crossing, p_prev, p_next, 0.1 * linear)?;

    // Surgery: mef anchor_prev → anchor_next across the strip face.
    let (he_a, he_b) =
        half_edge_pair_in_loop(brep, cand.strip_face, cand.anchor_prev, cand.anchor_next)?;
    let mef = brep
        .mef(he_a, he_b)
        .map_err(|e| format!("runoff mef: {e}"))?;
    if let Some(edge) = brep.edge_mut(mef.edge) {
        edge.curve = Some(CurveOnEdge {
            geometry: CurveGeometry::Nurbs(runoff),
            t_start: 0.0,
            t_end: 1.0,
        });
    }
    // A residual the density cap could not bring under the linear
    // tolerance is recorded, never hidden (tolerance policy).
    if deviation > linear && brep.edges.contains_key(mef.edge) {
        brep.floor_edge(mef.edge, deviation);
    }
    // The sliver = whichever face contains the corner vertex. Its
    // loop must be exactly the triangle [runoff edge, corner edge,
    // corner edge] — anything else means the mef cut somewhere
    // unexpected.
    let sliver = if loop_contains_vertex(brep, mef.face, cand.corner) {
        mef.face
    } else {
        cand.strip_face
    };
    let sliver_len = loop_len(brep, sliver)?;
    if sliver_len != 3 {
        return Err(format!("runoff sliver has {sliver_len} edges, expected 3"));
    }
    // Merge the sliver into the end face. kef keeps the face of the
    // half-edge it is given and kills the twin's — pass the END
    // FACE's half-edge so the sliver (which carries the sweep
    // surface) is the one that dies. (Passing the sliver side gave
    // the merged floor the SWEEP surface — the floor rendered as an
    // extrapolated fillet diving into the solid.)
    let shared = shared_half_edge(brep, sliver, cand.end_face)
        .ok_or("no shared edge between sliver and end face")?;
    let end_side = brep.half_edges[shared]
        .require_mate()
        .map_err(|e| e.to_string())?;
    brep.kef(end_side).map_err(|e| format!("runoff kef: {e}"))?;
    // Residual bridge edges at the corner: dissolve to fixpoint.
    loop {
        let mut bridge = None;
        let Some(face) = brep.faces.get(cand.end_face) else {
            break;
        };
        let start = brep.loops[face.outer_loop].half_edge;
        let mut he = start;
        for _ in 0..10_000 {
            let data = &brep.half_edges[he];
            let twin = data.require_mate().map_err(|e| e.to_string())?;
            if brep.half_edges[twin].loop_ == data.loop_ {
                bridge = Some(he);
                break;
            }
            he = data.next;
            if he == start {
                break;
            }
        }
        let Some(he) = bridge else { break };
        brep.dissolve_same_loop_bridge(he)
            .map_err(|e| format!("runoff bridge dissolve: {e}"))?;
    }
    // The corner vertex may be orphaned or 2-valent now; drop it if
    // orphaned (2-valent corners stay — they are legal).
    let orphan = brep
        .half_edges
        .iter()
        .all(|(_, he)| he.origin != cand.corner);
    if orphan {
        brep.vertices.remove(cand.corner);
    }
    Ok(())
}

/// Half-edge pair (at `a`, at `b`) in the same loop of `face`.
fn half_edge_pair_in_loop(
    brep: &BRep,
    face: FaceHandle,
    a: VertexHandle,
    b: VertexHandle,
) -> Result<(HalfEdgeHandle, HalfEdgeHandle), String> {
    let face_data = brep.faces.get(face).ok_or("face missing")?;
    let mut loops = vec![face_data.outer_loop];
    loops.extend(face_data.inner_loops.iter().copied());
    for lh in loops {
        let start = brep.loops.get(lh).ok_or("loop missing")?.half_edge;
        let (mut he_a, mut he_b) = (None, None);
        let mut he = start;
        for _ in 0..10_000 {
            let data = &brep.half_edges[he];
            if data.origin == a {
                he_a = Some(he);
            }
            if data.origin == b {
                he_b = Some(he);
            }
            he = data.next;
            if he == start {
                break;
            }
        }
        if let (Some(x), Some(y)) = (he_a, he_b) {
            return Ok((x, y));
        }
    }
    Err("anchors not in a common loop".into())
}

fn loop_len(brep: &BRep, face: FaceHandle) -> Result<usize, String> {
    let face_data = brep.faces.get(face).ok_or("face missing")?;
    let start = brep
        .loops
        .get(face_data.outer_loop)
        .ok_or("loop missing")?
        .half_edge;
    let mut n = 0;
    let mut he = start;
    for _ in 0..10_000 {
        n += 1;
        he = brep.half_edges[he].next;
        if he == start {
            break;
        }
    }
    Ok(n)
}

fn loop_contains_vertex(brep: &BRep, face: FaceHandle, v: VertexHandle) -> bool {
    let Some(face_data) = brep.faces.get(face) else {
        return false;
    };
    let Some(loop_) = brep.loops.get(face_data.outer_loop) else {
        return false;
    };
    let start = loop_.half_edge;
    let mut he = start;
    for _ in 0..10_000 {
        let data = &brep.half_edges[he];
        if data.origin == v {
            return true;
        }
        he = data.next;
        if he == start {
            break;
        }
    }
    false
}

/// Any half-edge of `face_a` whose twin lies in `face_b`.
fn shared_half_edge(brep: &BRep, face_a: FaceHandle, face_b: FaceHandle) -> Option<HalfEdgeHandle> {
    let face_data = brep.faces.get(face_a)?;
    let start = brep.loops.get(face_data.outer_loop)?.half_edge;
    let mut he = start;
    for _ in 0..10_000 {
        let data = &brep.half_edges[he];
        let twin_loop = brep.half_edges[data.mate()?].loop_;
        if brep.loops[twin_loop].face == face_b {
            return Some(he);
        }
        he = data.next;
        if he == start {
            break;
        }
    }
    None
}
