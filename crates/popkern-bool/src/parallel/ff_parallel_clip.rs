//! Per-pair clip-and-classify tail of the parallel face-pair scan —
//! split from `ff_parallel.rs` under the 500-line budget (PK-511).

use popkern_core::answer::Answer;
use popkern_core::geometry::close_call::nearer_parallel_than;
use popkern_core::geometry::intersection::SurfaceSurfaceIntersection;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::ff_parallel_residue;
use popkern_core::geometry::CurveEval;
use popkern_core::geometry::surface::SurfaceEval;

use super::ff_parallel_trace::{TraceFlags, trace_clip_input, trace_clip_output};
use super::{FacePairTask, PairInputs};
use crate::clip::clip_curve_to_faces_cached;
use crate::intersect::IntersectionRecord;

/// How far `p`, a record's point at `t`, lies off its carrier `s`: the
/// nearer of its projection and its own pcurve's image. The pcurve is the
/// chart-true witness (PK-474): on a multi-turn helical NURBS the cold
/// multisheet projection converges into the WRONG TURN and reads a phantom
/// ~pitch (measured 0.87 for the quarter-pitch rod's on-surface seam helix:
/// the honest record was dropped and the seam ladder lost one link). A
/// tangency BRIDGE stays caught either way: its 3D curve sits off the
/// surface its own pcurve evaluates onto (0.65 measured on the hex-corner
/// cone). A point that does not project is read by its pcurve alone.
fn off_carrier(
    s: &popkern_core::geometry::surface::SurfaceGeometry,
    uv_curve: &popkern_core::geometry::NurbsCurve,
    t: f64,
    p: &popkern_core::geometry::Point3,
) -> f64 {
    let q = uv_curve.point_at(t);
    let via_pcurve = s.point_at(q.x, q.y).distance_to(p);
    popkern_core::geometry::uv_projection::project_point_to_uv_multisheet(s, p)
        .map_or(via_pcurve, |(u, v)| {
            s.point_at(u, v).distance_to(p).min(via_pcurve)
        })
}

/// Clip one pair's shared SSI curves to the two faces and classify
/// tangency — the per-pair tail of the retired `process_one_pair`.
pub(super) fn clip_and_classify(
    task: &FacePairTask,
    inp: &PairInputs<'_>,
    result: &popkern_core::geometry::intersection::SurfaceSurfaceIntersectionResult,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    trace: TraceFlags,
) -> Vec<IntersectionRecord> {
    let FacePairTask { face_a, face_b, .. } = *task;
    let mut records = Vec::new();
    // Pair-level pierce junction inventory, shared by every record of
    // this pair (PK-511): the inventory is record-independent and a
    // multi-wrap pair carries one record per wrap.
    let mut pierce_cache = crate::clip::PierceInventoryCache::default();
    // A curve clear of either face yields no record and no residue:
    // its clip is skipped (PK-1166, `ff_parallel_reach`).
    let pad = super::ff_parallel_reach::REACH_TOLERANCES * tolerance.linear();
    for isect in &result.intersections {
        match isect {
            SurfaceSurfaceIntersection::Curve(curve)
                if [(inp.surf_a, &task.boxes[0]), (inp.surf_b, &task.boxes[1])]
                    .into_iter()
                    .any(|(s, b)| {
                        super::ff_parallel_reach::curve_clear_of_face(&curve.curve_3d, s, b, pad)
                    }) => {}
            SurfaceSurfaceIntersection::Curve(curve) => {
                let anchored = super::ff_parallel_anchor::anchored(
                    curve,
                    &task.anchors,
                    ((a, face_a), (b, face_b)),
                    tolerance,
                );
                let curve = anchored.as_ref().unwrap_or(curve);
                let mut residues: Vec<crate::clip::TrimResidue> = Vec::new();
                let clipped_list = clip_curve_to_faces_cached(
                    a,
                    face_a,
                    b,
                    face_b,
                    curve,
                    Some(&mut residues),
                    &mut pierce_cache,
                );
                let mut moved_ends = Vec::new();
                let residues_at = records.len();
                if trace.clip {
                    trace_clip_input(
                        face_a,
                        face_b,
                        inp.surf_a,
                        inp.surf_b,
                        curve,
                        clipped_list.len(),
                    );
                }
                for mut clipped in clipped_list {
                    if trace.clip {
                        use popkern_core::geometry::curve::CurveEval as _;
                        let (t0, t1) = clipped.curve_3d.parameter_range();
                        let p0 = clipped.curve_3d.point_at(t0);
                        let p1 = clipped.curve_3d.point_at(t1);
                        eprintln!(
                            "  [clip-piece] pre-refine t[{t0:.3},{t1:.3}] ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4})",
                            p0.x, p0.y, p0.z, p1.x, p1.y, p1.z
                        );
                    }
                    // Boundary-crossing endpoints refine onto the
                    // exact edge-curve x surface junction so the
                    // graph mints ONE node per junction (see
                    // clip_endpoint_refine). The ends of a
                    // boundary-coincident window are bisected onto
                    // their junctions already and stay.
                    let kept = |t: f64| {
                        let p = clipped.curve_3d.point_at(t);
                        !pierce_cache.is_boundary_coincident_end(&p, tolerance.linear())
                    };
                    let (t0, t1) = clipped.curve_3d.parameter_range();
                    let ends = (kept(t0), kept(t1));
                    let before = [clipped.curve_3d.point_at(t0), clipped.curve_3d.point_at(t1)];
                    crate::clip_endpoint_refine::refine_selected_endpoints_onto_boundaries(
                        a,
                        face_a,
                        inp.surf_a,
                        (inp.r1.0, inp.r1.1),
                        b,
                        face_b,
                        inp.surf_b,
                        (inp.r2.0, inp.r2.1),
                        &mut clipped,
                        curve,
                        tolerance,
                        ends,
                    );
                    let (r0, r1) = clipped.curve_3d.parameter_range();
                    let after = [clipped.curve_3d.point_at(r0), clipped.curve_3d.point_at(r1)];
                    moved_ends.extend(before.into_iter().zip(after));
                    if trace.clip {
                        trace_clip_output(face_a, face_b, &clipped);
                    }
                    // Zero-extent clip residue: a record whose whole
                    // clipped span is one point (seam-touch junction
                    // windows on periodic pairs) mints a self-loop
                    // shared edge in the merge graph that the fragment
                    // walk chews into mixed loops (measured: torus ×
                    // cylinder seam-tangent junction; the walk closed
                    // one 10-he loop over both fragments of the face).
                    // So is a piece whose crossings were resolved as one
                    // place (`round_a_touch`).
                    {
                        use popkern_core::geometry::curve::CurveEval as _;
                        let (c0, c1) = clipped.curve_3d.parameter_range();
                        let chord_span = clipped
                            .curve_3d
                            .point_at(c0)
                            .distance_to(&clipped.curve_3d.point_at(c1));
                        let mid_span = clipped
                            .curve_3d
                            .point_at(c0)
                            .distance_to(&clipped.curve_3d.point_at(0.5 * (c0 + c1)));
                        let merged_ends =
                            !curve.is_closed && round_a_touch(&curve.curve_3d, (c0, c1), tolerance);
                        if chord_span < tolerance.linear()
                            && (mid_span < tolerance.linear() || merged_ends)
                        {
                            continue;
                        }
                    }
                    // Surface honesty: a kept window's interior must
                    // lie ON both carrier surfaces. A near-tangent
                    // pair's marched trace can bridge two hyperbola
                    // branches through the tangency region where no
                    // real intersection exists; the tiny bridge
                    // windows survive the UV clip (their pcurve
                    // crossings look legitimate) and strand in the
                    // merge (measured, PK-464: the hex-corner
                    // chamfer ring cone grazing the across-flats
                    // plane at its base — two 0.007-span windows per
                    // wall, 0.65 OFF the cone, 4 half-claimed record
                    // sides). The gate sits far above the record-fit
                    // slop (~1e-4) and far below any bridge.
                    let both_analytic = !matches!(
                        inp.surf_a,
                        popkern_core::geometry::surface::SurfaceGeometry::Nurbs(_)
                    ) && !matches!(
                        inp.surf_b,
                        popkern_core::geometry::surface::SurfaceGeometry::Nurbs(_)
                    );
                    {
                        use popkern_core::geometry::curve::CurveEval as _;
                        let (c0, c1) = clipped.curve_3d.parameter_range();
                        // Analytic-analytic pairs use the tight band
                        // (their projected distances are exact). A
                        // NURBS carrier's multisheet distance can
                        // read a phantom ~0.08 for an on-surface
                        // point (the deep-grind pin), so mixed pairs
                        // keep only a COARSE structural-lie gate: a
                        // record piece sweeping the wrong way round a
                        // chart sits ~the feature radius off its
                        // carrier (measured 1.4 on the M5 tip-band
                        // arc that overwrapped the chamfer cone).
                        let band = if both_analytic {
                            tolerance.linear() * 1000.0
                        } else {
                            0.1_f64.max(tolerance.linear() * 1000.0)
                        };
                        let mut worst = 0.0_f64;
                        for k in 1..4 {
                            let t = c0 + (c1 - c0) * k as f64 / 4.0;
                            let p = clipped.curve_3d.point_at(t);
                            for (s, uv_curve) in [
                                (inp.surf_a, &clipped.curve_uv1),
                                (inp.surf_b, &clipped.curve_uv2),
                            ] {
                                worst = worst.max(off_carrier(s, uv_curve, t, &p));
                            }
                        }
                        if worst > band {
                            if trace.clip {
                                eprintln!(
                                    "  [clip-drop] A{face_a:?} x B{face_b:?}: window interior {worst:.4} off a carrier surface (tangency bridge)"
                                );
                            }
                            continue;
                        }
                        if trace.clip && worst > tolerance.linear() * 1000.0 {
                            eprintln!(
                                "  [clip-masked-phantom] A{face_a:?} x B{face_b:?}: interior {worst:.4} off a carrier (under the mixed-pair gate {band:.3})"
                            );
                        }
                    }
                    // NURBS carriers keep tuned behavior: the
                    // multisheet distance on a coiled wall can read a
                    // phantom deviation for an on-surface point, and
                    // the gate dropped a load-bearing deep-grind
                    // window (measured: the z=0.45 band-grind pin
                    // tore at 1021 open edges).
                    // Classify tangency at curve midpoint.
                    let (t0, t1) = clipped.curve_3d.parameter_range();
                    let t_mid = (t0 + t1) * 0.5;
                    let mid_uv1 = clipped.curve_uv1.point_at(t_mid);
                    let mid_uv2 = clipped.curve_uv2.point_at(t_mid);
                    let n1 = inp.surf_a.normal_at(mid_uv1.x, mid_uv1.y);
                    let n2 = inp.surf_b.normal_at(mid_uv2.x, mid_uv2.y);
                    let is_tangent =
                        nearer_parallel_than(&n1, &n2, tolerance.angular()) == Answer::Known(true);

                    records.push(IntersectionRecord {
                        residue_owner_a: None,
                        face_a,
                        face_b,
                        curve: clipped,
                        is_tangent,
                        is_coincident: false,
                        start_boundary: Default::default(),
                        end_boundary: Default::default(),
                    });
                }
                ff_parallel_residue::follow_sibling_ends(
                    &mut residues,
                    &moved_ends,
                    (inp.surf_a, inp.surf_b),
                    tolerance,
                );
                ff_parallel_residue::push_residue_records(
                    &mut records,
                    residues_at,
                    residues,
                    face_a,
                    face_b,
                    trace.clip,
                );
            }
            SurfaceSurfaceIntersection::CoincidentRegion { .. } => {
                // Coincident face pair — skip. Coincidence engine
                // records the overlap separately.
            }
        }
    }
    // PK-313: land clip-crossing endpoints exactly on their face
    // iso-boundaries (mechanism and honesty bounds in
    // `ff_junction_refine`).
    crate::parallel::ff_junction_refine::refine_record_junction_endpoints(
        &mut records,
        a,
        face_a,
        inp.surf_a,
        b,
        face_b,
        inp.surf_b,
        tolerance,
    );
    records
}

/// Whether the piece of `source` over `(c0, c1)`, whose ends were placed on
/// one junction, is the lens round a touch there: its two crossings stood
/// apart and it runs no farther than about the way between them. Two cones
/// half a tolerance into each other beside their rims, one's disc x the
/// other's cone dipping 2e-6 inside a rim between crossings 1.4e-4 apart,
/// both ends at the rim's touch: kept, it closed a loop the walk read as a
/// self-contact. A source passing one point twice (a double point's lobe)
/// keeps its piece: a lobe 2.6 long, its two marches into a tangent crossing
/// ending 3.4e-7 apart, was dropped as one, and a ball lost the lens it holds
/// over a cone (corpus RB-V 4448, SB-V 16895).
fn round_a_touch(
    source: &popkern_core::geometry::nurbs_curve::NurbsCurve,
    (c0, c1): (f64, f64),
    tolerance: &Tolerance,
) -> bool {
    use popkern_core::geometry::curve::CurveEval as _;
    const STATIONS: usize = 8;
    let (s0, s1) = source.parameter_range();
    if !(s0 <= c0 && c1 <= s1) {
        return false;
    }
    let start = source.point_at(c0);
    let between = start.distance_to(&source.point_at(c1));
    let farthest = (1..STATIONS)
        .map(|k| source.point_at(c0 + (c1 - c0) * k as f64 / STATIONS as f64))
        .map(|p| p.distance_to(&start))
        .fold(0.0, f64::max);
    between > tolerance.linear() && farthest <= 2.0 * between
}

#[cfg(test)]
mod tests {
    use super::*;
    use popkern_core::geometry::surface::SurfaceGeometry;
    use popkern_core::geometry::uv_projection::project_point_to_uv_multisheet;
    use popkern_core::geometry::{NurbsCurve, NurbsSurface, Point3};

    /// A point far off a free-form surface does not project: it counted as
    /// on the surface, and its pcurve was not asked.
    #[test]
    fn a_point_that_does_not_project_is_not_on_the_surface() {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let patch = SurfaceGeometry::Nurbs(NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: knots.clone(),
            knots_v: knots.clone(),
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
            ],
            weights: vec![1.0; 4],
            num_u: 2,
            num_v: 2,
        });
        let uv = NurbsCurve {
            degree: 1,
            control_points: vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)],
            weights: vec![1.0; 2],
            knots,
        };
        let p = Point3::new(0.5, 0.5, 50.0);
        assert_eq!(project_point_to_uv_multisheet(&patch, &p), None);
        assert!((off_carrier(&patch, &uv, 0.5, &p) - 50.0).abs() < 1e-9);
    }

    /// A lens between crossings 1.4e-4 apart is a touch's; a lobe whose ends
    /// miss each other by 3e-7 is a curve. Recorded failing state: the lobe
    /// went with the lens (corpus RB-V 4448).
    #[test]
    fn a_lens_between_near_crossings_is_a_touch_and_a_lobe_is_not() {
        use popkern_core::geometry::Point3;
        use popkern_core::geometry::nurbs_curve::NurbsCurve;
        let through = |p: [[f64; 2]; 4]| NurbsCurve {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control_points: p.iter().map(|q| Point3::new(q[0], q[1], 0.0)).collect(),
            weights: vec![1.0; 4],
        };
        let tol = Tolerance::default();
        let lens = through([[0.0, 0.0], [5e-5, 2e-6], [9e-5, 2e-6], [1.4e-4, 0.0]]);
        assert!(round_a_touch(&lens, (0.0, 1.0), &tol));
        let lobe = through([[0.0, 0.0], [1.0, 1.0], [1.0, -1.0], [3e-7, 0.0]]);
        assert!(!round_a_touch(&lobe, (0.0, 1.0), &tol));
    }
}
