//! Window-SET clipping of intersection records to face boundaries.
//!
//! A record curve can enter and leave a face's trimmed domain several
//! times — an analytic sphere×plane circle crosses a cube face's
//! bounds four times, a line through a reflex outline twice per bite.
//! The per-face verdict is therefore a set of in-face parameter
//! windows ([`UvClipResult::Windows`]), and the joint verdict is the
//! pairwise intersection of the two faces' window sets (mod the
//! parameter period for closed records). Every surviving window
//! becomes its own clipped `CurveOnSurface` — collapsing them to one
//! span (the pre-PK-111 behavior) manufactured records that ran
//! THROUGH regions outside the face and over foreign junctions.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::clip_residue_reach::residue_ends_on_owner_boundary;
use super::clip_uv::{UvClipResult, clip_curve_to_crossings, clip_curve_wrapped, uv_clip_one_face};

#[path = "clip_window_sets.rs"]
mod clip_window_sets;
use clip_window_sets::{
    intersect_window_sets, record_is_transversal, subtract_window_sets, trace_record_geometry,
};

/// Trim-residue emission gate (PK-465): residue records partition a
/// face wherever the OTHER operand's surface crosses it beyond the
/// shared trim window. Built end to end (emission here, kept-flank
/// filtering at insertion, single-face registration, slit-aware wedge
/// matching in the walk).
const EMIT_TRIM_RESIDUES: bool = true;

/// Clip an intersection record to both faces' trimmed UV domains.
/// Returns EVERY in-face span as its own `CurveOnSurface` (empty =
/// the record misses at least one face entirely). A record judged
/// in-face over its whole closed range survives as a single closed
/// clone.
pub(crate) fn clip_curve_uv_space(
    brep_a: &BRep,
    face_a: FaceHandle,
    brep_b: &BRep,
    face_b: FaceHandle,
    curve: &CurveOnSurface,
    residues: Option<&mut Vec<crate::clip::TrimResidue>>,
    cache: &mut super::clip_pierce_cache::PierceInventoryCache,
) -> Vec<CurveOnSurface> {
    // OFF-PRINCIPAL-BRANCH RETRY (PK-480, PK-564): a record pcurve can
    // sit whole periods from a face whose chart occupies a NEGATIVE
    // branch (the angled tap's entry-cone face at u ∈ [−2π, 0]; the
    // cone×top-face conic was authored at u ∈ [2π, 4π]) or OVERFLOWS
    // the principal cell (a chamfer cone charted on [π/2, 5π/2]). The tuned single-period
    // normalization inside crossing detection FOLDS into [0, period)
    // and provably cannot reach such a chart — and it is internal, so
    // every containment vote, window verdict, and residue judged the
    // raw branch anyway: the closed conic dropped whole and the
    // served body kept a phantom flap above the entry face (21 open
    // mesh edges). The retry is scoped to NOTHING-PRODUCED: the tuned
    // pass runs first, byte-identical, and only a record it clipped
    // away entirely (no pieces, no residues) is re-clipped with its
    // pcurve translated onto the face's branch — a record that
    // produced anything keeps its tuned output (the flush-gusset
    // union has a negative-branch face whose producing records must
    // not move).
    // One v-branch per torus band, before any clip stage (PK-775).
    let mut on_branch = curve.clone();
    super::clip_branch_normalize::normalize_v_branch(brep_a, face_a, &mut on_branch.curve_uv1);
    super::clip_branch_normalize::normalize_v_branch(brep_b, face_b, &mut on_branch.curve_uv2);
    let curve = &on_branch;
    let mut first_residues: Vec<crate::clip::TrimResidue> = Vec::new();
    let out = clip_curve_uv_space_tuned(
        brep_a,
        face_a,
        brep_b,
        face_b,
        curve,
        Some(&mut first_residues),
        cache,
    );
    let adopt = |chosen: Vec<crate::clip::TrimResidue>| {
        if let Some(res) = residues {
            res.extend(chosen);
        }
    };
    if out.is_empty() && first_residues.is_empty() {
        let a = align_off_principal_branch_side(brep_a, face_a, &curve.curve_uv1);
        let b = align_off_principal_branch_side(brep_b, face_b, &curve.curve_uv2);
        if a.is_some() || b.is_some() {
            let mut adjusted = curve.clone();
            if let Some(c) = a {
                adjusted.curve_uv1 = c;
            }
            if let Some(c) = b {
                adjusted.curve_uv2 = c;
            }
            if popkern_core::trace::trace_enabled("clip") {
                eprintln!(
                    "  [uvclip] {face_a:?}x{face_b:?}: off-principal-branch retry (tuned pass empty)"
                );
            }
            let mut retry_residues: Vec<crate::clip::TrimResidue> = Vec::new();
            let retry = clip_curve_uv_space_tuned(
                brep_a,
                face_a,
                brep_b,
                face_b,
                &adjusted,
                Some(&mut retry_residues),
                cache,
            );
            if !retry.is_empty() || !retry_residues.is_empty() {
                adopt(retry_residues);
                return retry;
            }
        }
    }
    adopt(first_residues);
    out
}

/// The tuned clip body — see [`clip_curve_uv_space`] for the
/// off-principal-branch retry wrapper.
fn clip_curve_uv_space_tuned(
    brep_a: &BRep,
    face_a: FaceHandle,
    brep_b: &BRep,
    face_b: FaceHandle,
    curve: &CurveOnSurface,
    residues: Option<&mut Vec<crate::clip::TrimResidue>>,
    cache: &mut super::clip_pierce_cache::PierceInventoryCache,
) -> Vec<CurveOnSurface> {
    let trace = popkern_core::trace::trace_enabled("clip");
    if trace {
        trace_record_geometry(brep_b, face_a, face_b, curve);
    }
    // Open records may take decisive multi-windows only when the
    // record is TRANSVERSAL — the two faces' surface normals disagree
    // along it. Flush/coincident boundary-running traces (parallel
    // normals) keep the tuned crossing-hull contract (PK-114).
    // SCOPE (PK-472): pierce authority and residue emission serve
    // the graze-junction classes of ANALYTIC/swept faces (a handful
    // of boundary edges — tap, nut, rod mouths). A sketch-derived
    // polygon face defeats both: the pierce inventory is
    // O(boundary-edges × records) (the impeller's 406-point star ×
    // its blade records turned a 40 ms subtraction into 935 s), and
    // its residue swarm destabilized the star-cut walk (broken
    // half-edge cycle, 1.4e-2 loop gap — a served baseline). Faces
    // beyond the edge-count scope keep the tuned machinery
    // byte-identical.
    let in_pierce_scope = |brep: &BRep, face: FaceHandle| -> bool {
        crate::clip_endpoint_refine::boundary_edges(brep, face).len() <= 64
    };
    let pierce_scope = in_pierce_scope(brep_a, face_a) && in_pierce_scope(brep_b, face_b);
    let open_windows_allowed =
        !curve.is_closed && record_is_transversal(brep_a, face_a, brep_b, face_b, curve);
    // A CLOSED record lying along BOTH faces' boundaries is an edge the
    // operands already share (PK-847: a tube butted against a boss of
    // its own radius — the tube wall meets the boss's end disc on the
    // disc's rim, which is also the tube's end rim). Its numerical
    // crossings opened windows and the split tried to cut the disc
    // along its own rim. The boundaries carry that topology (PK-114).
    // On ONE boundary only it partitions the other face (a countersunk
    // head's bottom rim across the shank wall) and stays.
    if curve.is_closed
        && super::clip_windows_clearance::rides_face_boundary(brep_a, face_a, &curve.curve_uv1)
        && super::clip_windows_clearance::rides_face_boundary(brep_b, face_b, &curve.curve_uv2)
    {
        if trace {
            eprintln!("  [uvclip] {face_a:?}x{face_b:?}: closed record rides both rims: dropped");
        }
        return Vec::new();
    }
    // Chart-cell route (PK-304): doubly-periodic faces take
    // folded-containment windows (see `chart_cell`); everything else
    // keeps the tuned crossing machinery.
    let closed = curve.is_closed;
    let clip_one = |brep: &BRep, face: FaceHandle, uv| {
        super::chart_cell::cell_clip(brep, face, uv, closed).unwrap_or_else(|| {
            let mut met = Vec::new();
            let allowed = (closed, open_windows_allowed);
            let tuned = uv_clip_one_face(brep, face, uv, allowed, &mut met);
            super::clip_boundary_gaps::cut_boundary_gaps(brep, face, uv, (closed, &met), tuned)
        })
    };
    let mut clip_a = clip_one(brep_a, face_a, &curve.curve_uv1);
    let mut clip_b = clip_one(brep_b, face_b, &curve.curve_uv2);
    // A closed record read outside a face may ride its boundary edge
    // within the reach between two junctions: that stretch is the edge,
    // lying on the other face (`clip_boundary_coincident`, PK-1311).
    let mut coincident_points: Vec<(f64, popkern_core::geometry::Point3)> = Vec::new();
    if curve.is_closed && pierce_scope {
        for (clip, x_is_a) in [(&mut clip_a, true), (&mut clip_b, false)] {
            if !matches!(clip, UvClipResult::Outside) {
                continue;
            }
            let ((bx, fx), (bo, fo)) = if x_is_a {
                ((brep_a, face_a), (brep_b, face_b))
            } else {
                ((brep_b, face_b), (brep_a, face_a))
            };
            if let Some((ws, pts)) =
                super::clip_boundary_coincident::boundary_coincident_windows(bx, fx, bo, fo, curve)
            {
                if trace {
                    eprintln!("  [uvclip] {fx:?}: boundary-coincident stretches {ws:?}");
                }
                *clip = UvClipResult::Windows(ws);
                cache.record_boundary_coincident(pts.iter().map(|q| q.1));
                coincident_points.extend(pts);
            }
        }
    }

    let name = |r: &UvClipResult| match r {
        UvClipResult::NoPcurves => "NoPcurves".to_string(),
        UvClipResult::Outside => "Outside".to_string(),
        UvClipResult::Windows(ws) => format!(
            "Windows[{}]",
            ws.iter()
                .map(|(e, x)| format!("({e:.3},{x:.3})"))
                .collect::<Vec<_>>()
                .join(",")
        ),
    };
    if matches!(clip_a, UvClipResult::Outside) || matches!(clip_b, UvClipResult::Outside) {
        if trace {
            eprintln!(
                "  [uvclip] dropped: A={} B={}",
                name(&clip_a),
                name(&clip_b)
            );
        }
        // DROPPED-SIDE RESIDUES (PK-465): see `dropped_side_residues`.
        if let Some(res) = residues
            && EMIT_TRIM_RESIDUES
            && open_windows_allowed
            && pierce_scope
        {
            super::clip_residue_reach::dropped_side_residues(
                (brep_a, face_a),
                (brep_b, face_b),
                curve,
                (&clip_a, &clip_b),
                res,
            );
        }
        return Vec::new();
    }
    if matches!(clip_a, UvClipResult::NoPcurves) && matches!(clip_b, UvClipResult::NoPcurves) {
        return vec![curve.clone()];
    }
    if trace {
        eprintln!(
            "  [uvclip] {face_a:?}x{face_b:?}: A={} B={}",
            name(&clip_a),
            name(&clip_b)
        );
    }

    let (t_min, t_max) = curve.curve_3d.parameter_range();
    // Residues are only meaningful for a side that produced REAL
    // windows: the NoPcurves full-range default is no trim knowledge,
    // and subtracting from it would fabricate chart-wide residues.
    let a_real = matches!(clip_a, UvClipResult::Windows(_));
    let b_real = matches!(clip_b, UvClipResult::Windows(_));
    let windows_of = |r: UvClipResult| -> Vec<(f64, f64)> {
        match r {
            UvClipResult::Windows(ws) => ws,
            // NoPcurves on one side: that face imposes no constraint.
            _ => vec![(t_min, t_max)],
        }
    };
    let wa = windows_of(clip_a);
    let wb = windows_of(clip_b);
    let mut joint = intersect_window_sets(&wa, &wb, t_min, t_max, curve.is_closed);

    // PIERCE AUTHORITY — mechanism and measured rationale in
    // `clip_pierce_windows::apply_pierce_authority`. Scoped to
    // transversal OPEN records with no wrapped tuned window: the
    // wrapped/closed bookkeeping keeps its tuned path.
    let boundary_coincident = !coincident_points.is_empty();
    let mut junction_points: Vec<(f64, popkern_core::geometry::Point3)> = coincident_points;
    if open_windows_allowed && pierce_scope && joint.iter().all(|w| w.1 <= t_max + 1e-12) {
        let (j2, jp) = super::clip_pierce_windows::apply_pierce_authority(
            brep_a, face_a, brep_b, face_b, curve, t_min, t_max, joint, trace, cache,
        );
        joint = j2;
        junction_points = jp;
    }
    if trace && joint.len() > 1 {
        eprintln!(
            "  [uvclip] {} in-face windows survive the joint clip",
            joint.len()
        );
    }

    // Pin a piece end whose window bound is a pierce junction onto
    // the junction's exact 3D point (PK-472): the clipped end
    // otherwise evaluates on the record's fitted curve, and two
    // records meeting at one junction mint duplicate nodes a lateral
    // slop apart (~6e-4 measured on the m6 nut's mouth corner — the
    // assembled shell failed validation on the gap).
    let span_all = (t_max - t_min).abs().max(1e-12);
    let surfs = (
        brep_a
            .faces
            .get(face_a)
            .and_then(|f| f.surface.as_ref())
            .map(|s| &s.geometry),
        brep_b
            .faces
            .get(face_b)
            .and_then(|f| f.surface.as_ref())
            .map(|s| &s.geometry),
    );
    let pin_gate = Tolerance::default()
        .linear()
        .max(Tolerance::default().linear())
        * 2000.0;
    let pin_junction_ends = |piece: &mut CurveOnSurface, t_enter: f64, t_exit: f64| {
        let (Some(sa), Some(sb)) = surfs else {
            return;
        };
        for &(tj, pj) in &junction_points {
            for (bound, end) in [(t_enter, false), (t_exit, true)] {
                // Window bounds are the pierce params themselves
                // when the override fired — exact match, with a 3D
                // fit-slop gate as the safety.
                if (tj - bound).abs() < span_all * 1.0e-6 {
                    let p_end = if end {
                        let (_, t1) = piece.curve_3d.parameter_range();
                        piece.curve_3d.point_at(t1)
                    } else {
                        let (t0, _) = piece.curve_3d.parameter_range();
                        piece.curve_3d.point_at(t0)
                    };
                    if p_end.distance_to(&pj) < pin_gate {
                        crate::clip_endpoint_refine::set_endpoint_3d_uv(
                            piece,
                            end,
                            pj,
                            sa,
                            sb,
                            &Tolerance::default(),
                        );
                    }
                }
            }
        }
    };

    // TRIM-RESIDUE extraction (PK-465): the spans inside ONE face's
    // trim but outside the other's still partition that one face —
    // beyond the shared window the other operand's SURFACE keeps
    // crossing this face, and regions on its two sides must not walk
    // as one fragment (the angled tap's flank merged its above-plate
    // and in-material parts around each z-plane record endpoint and
    // classified them with one verdict). Scoped to transversal OPEN
    // records, the same contract as decisive windows.
    // A span from the record's own domain end that stops inside the
    // owner face partitions nothing (`clip_residue_reach`).
    if let Some(res) = residues
        && EMIT_TRIM_RESIDUES
        && open_windows_allowed
        && pierce_scope
        && joint.iter().all(|w| w.1 <= t_max + 1e-12)
    {
        let span_eps = (t_max - t_min).abs().max(1e-12) * 1e-6;
        let mut push_residues = |mine: &[(f64, f64)], owner_is_a: bool| {
            let (owner, face) = if owner_is_a {
                (brep_a, face_a)
            } else {
                (brep_b, face_b)
            };
            let other = if owner_is_a {
                ((brep_b, face_b), &curve.curve_uv2)
            } else {
                ((brep_a, face_a), &curve.curve_uv1)
            };
            for (t_enter, t_exit) in subtract_window_sets(mine, &joint) {
                if t_exit - t_enter < span_eps
                    || !super::clip_residue_reach::off_span_in_opening(
                        other.0,
                        other.1,
                        (t_enter, t_exit),
                    )
                    || !residue_ends_on_owner_boundary(
                        owner,
                        face,
                        &curve.curve_3d,
                        (t_enter, t_exit),
                    )
                {
                    continue;
                }
                let (Some(clipped_3d), Some(clipped_uv1), Some(clipped_uv2)) = (
                    clip_curve_to_crossings(&curve.curve_3d, t_enter, t_exit),
                    clip_curve_to_crossings(&curve.curve_uv1, t_enter, t_exit),
                    clip_curve_to_crossings(&curve.curve_uv2, t_enter, t_exit),
                ) else {
                    continue;
                };
                let mut piece = CurveOnSurface {
                    curve_3d: clipped_3d,
                    curve_uv1: clipped_uv1,
                    curve_uv2: clipped_uv2,
                    is_closed: false,
                    account: curve.account_between(t_enter, t_exit),
                };
                pin_junction_ends(&mut piece, t_enter, t_exit);
                // Which ends abut a joint window — the shared cut
                // bounds a kept sibling also carries. Those ends
                // (and ONLY those) must take the same endpoint
                // refinement the sibling gets (PK-472).
                let bound_eps = (t_max - t_min).abs().max(1e-12) * 1e-9;
                let shared = (
                    joint.iter().any(|w| {
                        (w.1 - t_enter).abs() < bound_eps || (w.0 - t_enter).abs() < bound_eps
                    }),
                    joint.iter().any(|w| {
                        (w.0 - t_exit).abs() < bound_eps || (w.1 - t_exit).abs() < bound_eps
                    }),
                );
                res.push((owner_is_a, piece, shared));
            }
        };
        if a_real {
            push_residues(&wa, true);
        }
        if b_real {
            push_residues(&wb, false);
        }
    }

    let mut out = Vec::new();
    for (t_enter, t_exit) in joint {
        if t_exit - t_enter < 1e-15 {
            continue;
        }
        if curve.is_closed && (t_enter - t_min).abs() < 1e-12 && (t_exit - t_max).abs() < 1e-12 {
            out.push(curve.clone());
            continue;
        }
        let wrapped = t_exit > t_max + 1e-12;
        let extract = |c: &NurbsCurve| -> Option<NurbsCurve> {
            if wrapped {
                clip_curve_wrapped(c, t_enter, t_exit)
            } else {
                clip_curve_to_crossings(c, t_enter, t_exit)
            }
        };
        let (Some(clipped_3d), Some(clipped_uv1), Some(clipped_uv2)) = (
            extract(&curve.curve_3d),
            extract(&curve.curve_uv1),
            extract(&curve.curve_uv2),
        ) else {
            continue;
        };
        let mut piece = CurveOnSurface {
            curve_3d: clipped_3d,
            curve_uv1: clipped_uv1,
            curve_uv2: clipped_uv2,
            is_closed: false,
            account: curve.account_between(t_enter, t_exit),
        };
        // A boundary-coincident stretch may run across the closure: its
        // ends pin as any junction-bounded window's; other wrapped
        // pieces keep the tuned closure bookkeeping.
        if !wrapped || boundary_coincident {
            pin_junction_ends(&mut piece, t_enter, t_exit);
        }
        if !wrapped && open_windows_allowed && pierce_scope {
            super::clip_junction_pins::pin_shallow_crossing_ends(
                &mut piece,
                (brep_a, face_a),
                (brep_b, face_b),
                curve,
                surfs,
                cache,
            );
        }
        out.push(piece);
    }
    out
}

use super::clip_negative_branch::align_off_principal_branch_side;
