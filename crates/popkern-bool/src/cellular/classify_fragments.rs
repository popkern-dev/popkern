//! Fragment classification for the cellular pipeline (PK-496 split
//! from `boolean.rs` under the 500-line budget): per-fragment
//! sampling via `fragment_classify_one`, the PK-494 record-side
//! witness post-pass, and the A-side verdict-propagation planner
//! (`fragment_propagation`) that replaces O(fragments) rays with
//! O(components + audits) on multi-wrap workpiece faces.

use popkern_core::answer::Answer;
use popkern_core::attempt::Climb;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;

/// A face and its bounding box.
type FaceBox = (popkern_core::topology::FaceHandle, Aabb);
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::error::{BoolDiagnostics, BoolError, BoolOperation, PointClassification};
use crate::merge::fragment_classify::FragmentSelection;
use crate::merge::graph::{IntersectionGraph, Operand};
use crate::merge::walk::Fragment;

/// Keep-one-skin selection rules with contact ORIENTATION where
/// known: COORIENTED contact (both outward normals agree) means the
/// two boundaries coincide as the same skin — union/intersect keep
/// exactly one copy (operand A's), and subtract drops A's piece (the
/// removed region sits directly behind it, opening the mouth).
/// ANTI-oriented contact means the bodies face each other across the
/// surface — the union of the two materials makes it interior
/// (drop), while a subtract leaves the wall intact (keep). Unknown
/// orientation keeps the historical cooriented assumption.
pub(super) fn selection_for(
    op: BoolOperation,
    own_operand: Operand,
    class: PointClassification,
    cooriented: Option<bool>,
) -> FragmentSelection {
    let (keep, flip) = match op {
        BoolOperation::Union => (
            class == PointClassification::Outside
                || (own_operand == Operand::A
                    && class == PointClassification::OnBoundary
                    && cooriented != Some(false)),
            false,
        ),
        BoolOperation::Intersection => (
            class == PointClassification::Inside
                || (own_operand == Operand::A
                    && class == PointClassification::OnBoundary
                    && cooriented != Some(false)),
            false,
        ),
        BoolOperation::Subtraction => match own_operand {
            Operand::A => (
                class == PointClassification::Outside
                    || (class == PointClassification::OnBoundary && cooriented != Some(true)),
                false,
            ),
            _ /* B */ => (class == PointClassification::Inside, true),
        },
    };
    FragmentSelection { keep, flip }
}

/// The opposite plain verdict (propagation flips across transversal
/// records; only Inside/Outside ever propagate).
fn flipped(class: Answer<PointClassification>) -> Answer<PointClassification> {
    class.map(|c| match c {
        PointClassification::Inside => PointClassification::Outside,
        PointClassification::Outside => PointClassification::Inside,
        other => other,
    })
}

popkern_core::ladder! {
    /// How the fragments of one connected group are told inside from
    /// outside.
    pub(crate) enum VerdictRung: "fragment verdict" {
        /// From one of them, turned over at each crossing and audited.
        Propagated => "seed and flip parity",
        /// Each by its own rays: the same verdicts, slower.
        OneRayEach => "one ray per fragment",
    }
}

/// Classify fragments using cellular logic: determine which volumetric
/// cell each fragment borders, then select based on cell membership.
///
/// For each fragment:
/// 1. Sample a point on the fragment
/// 2. Test it against the OTHER body via point-in-solid — or, on an
///    audited A-side propagation component, derive the verdict from
///    the component seed's ray with flip parity (PK-496)
/// 3. Apply the operation predicate
#[allow(clippy::too_many_arguments)]
pub(super) fn classify_fragments_cellular(
    fragments: &[Fragment],
    graph: &IntersectionGraph,
    brep_a: &BRep,
    brep_b: &BRep,
    op: BoolOperation,
    tolerance: &Tolerance,
    face_overlaps: &[crate::coincidence::types::FaceOverlap],
    (aabbs_a, aabbs_b): (&[FaceBox], &[FaceBox]),
) -> Result<Vec<FragmentSelection>, BoolDiagnostics> {
    // The operands' face boxes, as the intersection stage computed them
    // (the classifier re-boxed both whole bodies on every boolean).
    let (aabbs_a, aabbs_b) = (aabbs_a.to_vec(), aabbs_b.to_vec());

    // Faces participating in a COINCIDENT overlap pair: fragments of
    // these lie in the other body's boundary plane, so a raw sample
    // has ill-defined ray parity (measured: two mirror-image cap
    // fragments classified Inside on one side and Outside on the
    // other — the kept duplicate skin went non-manifold). They are
    // routed to the offset-pair classifier, whose (in, out) verdict
    // maps to OnBoundary and the operation's keep-one-skin rules.
    let overlap_a: popkern_math::hash::FastHashSet<_> =
        face_overlaps.iter().map(|fo| fo.face_a).collect();
    let overlap_b: popkern_math::hash::FastHashSet<_> =
        face_overlaps.iter().map(|fo| fo.face_b).collect();

    // Probe offset for side/coorientation sampling. It must sit
    // decades ABOVE the linear tolerance band (so boundary parity
    // noise cannot flip a verdict) yet decades BELOW feature scale
    // (so the probe point stays within the local cell). The old
    // `linear × 1e3` scaling honored only the first bound: at a
    // coarse linear tolerance of 1e-4 the ±16× retry probes stepped
    // 1.6 — clear outside a unit-sized model — and every
    // coincident-skin verdict degraded to parity noise (measured:
    // flush cube∪cube at 1e-4 kept both overlap skins, χ = −10,
    // 16 open edges). Cap by the combined model diagonal; the floor
    // stays above the tolerance band even for tiny models.
    let model_diag = {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for brep in [brep_a, brep_b] {
            for (_, v) in &brep.vertices {
                for (i, c) in [v.position.x, v.position.y, v.position.z]
                    .into_iter()
                    .enumerate()
                {
                    lo[i] = lo[i].min(c);
                    hi[i] = hi[i].max(c);
                }
            }
        }
        let d = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    };
    let probe_eps = if model_diag.is_finite() && model_diag > 0.0 {
        (tolerance.linear() * 1.0e3)
            .max(1.0e-3 * popkern_core::tuned_scale())
            .min(model_diag * 2.0e-3)
            .max(tolerance.linear() * 8.0)
    } else {
        (tolerance.linear() * 1.0e3).max(1.0e-3 * popkern_core::tuned_scale())
    };
    // The coarser retry scale (corner-graze disambiguation) obeys the
    // same upper bound: an unclamped ×16 retry at linear=1e-2 probed
    // 1.28 — half the model away — read the far side of the solid,
    // and the trust-the-coarser-scale rule overrode a CORRECT
    // fine-scale verdict (measured: cube∪sphere at 1e-2 dropped the
    // sphere wall, χ = 8). When the clamp collapses the ladder the
    // retry degenerates to the fine scale, which is simply a no-op.
    let probe_eps_coarse = if model_diag.is_finite() && model_diag > 0.0 {
        (probe_eps * 16.0).min(model_diag * 5.0e-2).max(probe_eps)
    } else {
        probe_eps * 16.0
    };

    let (rays_a, rays_b) = (
        crate::classify::RaySolid::new(brep_a, &aabbs_a),
        crate::classify::RaySolid::new(brep_b, &aabbs_b),
    );
    let ctx = super::fragment_classify_one::ClassifyCtx {
        graph,
        brep_a,
        brep_b,
        aabbs_a: &aabbs_a,
        aabbs_b: &aabbs_b,
        overlap_a: &overlap_a,
        overlap_b: &overlap_b,
        probe_eps,
        probe_eps_coarse,
        tolerance,
        rays_a: &rays_a,
        rays_b: &rays_b,
    };

    let n = fragments.len();
    let degenerate: Vec<bool> = fragments
        .iter()
        .map(|f| super::fragment_sample_helpers::is_degenerate_fragment(graph, f, tolerance))
        .collect();

    // A-side verdict propagation plan (PK-496): audited components
    // classify from one seed ray + flip parity instead of a ray per
    // wrap-band fragment.
    let plan = super::fragment_propagation::build_plan(
        graph,
        fragments,
        &degenerate,
        &overlap_a,
        brep_a,
        brep_b,
    );
    let deferred: Vec<Option<usize>> = match &plan {
        Some(p) => p.deferred.clone(),
        None => vec![None; n],
    };

    // Pass 1: sample-and-classify everything that is not deferred to
    // a component verdict (seeds and audits are NOT deferred).
    let mut results: Vec<Option<super::fragment_classify_one::Reading>> =
        (0..n).map(|_| None).collect();
    let far = super::fragment_far::FarGate::new(
        &aabbs_a,
        &aabbs_b,
        probe_eps_coarse + tolerance.linear() * 10.0,
    );
    for i in 0..n {
        if degenerate[i] || deferred[i].is_some() {
            continue;
        }
        let own_boxes = match fragments[i].face.operand {
            Operand::A => &aabbs_a,
            _ /* B */ => &aabbs_b,
        };
        results[i] = Some(if far.is_far(graph, &fragments[i], own_boxes) {
            let anchor = super::fragment_sample_helpers::sample_fragment_point(
                graph,
                &fragments[i].outer_loop,
            );
            (anchor, Answer::Known(PointClassification::Outside), None)
        } else {
            super::fragment_classify_one::sample_and_classify(&ctx, &fragments[i])
        });
    }

    // Pass 2: resolve components. A seed that is not plain In/Out, or
    // any audit ray disagreeing with its propagated expectation,
    // declines the component back to the per-fragment path.
    let mut component_audited = vec![false; n];
    if let Some(plan) = &plan {
        for comp in &plan.components {
            let mut climb = Climb::new(&VerdictRung::ALL);
            while let Some(rung) = climb.next_rung() {
                match rung {
                    VerdictRung::Propagated => {
                        let seed_class = results[comp.seed].as_ref().map(|r| r.1);
                        let propagatable = matches!(
                            seed_class,
                            Some(Answer::Known(
                                PointClassification::Inside | PointClassification::Outside
                            ))
                        );
                        // Audits decide in depth order. One that is not plain
                        // In/Out (its sample sits on operand B's boundary) is
                        // inconclusive: it neither confirms nor contradicts, and
                        // the next reserve is ray-classified in its place. Any
                        // decisive disagreement declines the component.
                        use crate::propagation_report::PropagationDeclineReason as Decline;
                        let decline = if propagatable {
                            let mut decisive = 0usize;
                            let mut agree = true;
                            let mut candidates = comp.audits.iter().chain(&comp.reserves);
                            while agree && decisive < comp.audits.len() {
                                let Some(&(a, par)) = candidates.next() else {
                                    break;
                                };
                                let got = results[a]
                                    .get_or_insert_with(|| {
                                        super::fragment_classify_one::sample_and_classify(
                                            &ctx,
                                            &fragments[a],
                                        )
                                    })
                                    .1;
                                if matches!(
                                    got,
                                    Answer::Known(
                                        PointClassification::Inside | PointClassification::Outside
                                    )
                                ) {
                                    decisive += 1;
                                    agree = seed_class.map(|c| if par { flipped(c) } else { c })
                                        == Some(got);
                                }
                            }
                            if !agree {
                                Some(Decline::AuditDisagrees)
                            } else if decisive < comp.audits.len() {
                                Some(Decline::AuditsInconclusive)
                            } else {
                                None
                            }
                        } else {
                            Some(Decline::SeedNotPlain)
                        };
                        if decline.is_none() {
                            let mut filled = 0usize;
                            for &(m, par) in &comp.members {
                                // EVERY member of an accepted component is
                                // component-audited: the seed and audit rays were
                                // verified mutually consistent under flip parity,
                                // and the rest derive from them. Marking them all
                                // exempts them from the witness override
                                // post-pass — overriding a seed while its
                                // dependents keep seed-derived verdicts is
                                // incoherent by construction, and under the
                                // post-PK-496 SPARSE vote consensus exactly that
                                // happened (PK-512, measured at len 110: two wall
                                // seed/audit fragments flipped Outside->Inside by
                                // a thin calibration, two wall pieces dropped,
                                // their boundary records went half-claimed, and
                                // the assembly declined non-manifold).
                                component_audited[m] = true;
                                if deferred[m].is_some()
                                    && results[m].is_none()
                                    && let Some(seed) = seed_class
                                {
                                    let class = if par { flipped(seed) } else { seed };
                                    let sample =
                                        super::fragment_sample_helpers::sample_fragment_point(
                                            graph,
                                            &fragments[m].outer_loop,
                                        );
                                    results[m] = Some((sample, class, None));
                                    filled += 1;
                                }
                            }
                            if popkern_core::trace::trace_enabled("cellular") {
                                eprintln!(
                                    "  [propagate] component of {}: seed {:?} {seed_class:?}, {} audits agree, {filled} propagated",
                                    comp.members.len(),
                                    fragments[comp.seed].face,
                                    comp.audits.len()
                                );
                            }
                            climb.served();
                        } else if let Some(reason) = decline {
                            climb.fell_back(crate::propagation_report::decline(
                                comp.members.len(),
                                reason,
                            ));
                        }
                    }
                    VerdictRung::OneRayEach => {
                        for &(m, _) in &comp.members {
                            if results[m].is_none() {
                                results[m] =
                                    Some(super::fragment_classify_one::sample_and_classify(
                                        &ctx,
                                        &fragments[m],
                                    ));
                            }
                        }
                        climb.served();
                    }
                }
            }
        }
    }

    let flags = (&degenerate[..], &deferred[..]);
    super::lens_fragments::reclassify_lenses(&ctx, fragments, flags, &mut results);

    // Pass 3: selections in fragment order + witness vote collection.
    let mut selections = Vec::with_capacity(n);
    let mut witness_pending: Vec<super::classify_witness::PendingWitness> = Vec::new();
    for (i, fragment) in fragments.iter().enumerate() {
        if degenerate[i] {
            if popkern_core::trace::trace_enabled("cellular") {
                eprintln!(
                    "  [sel] {:?} outer={} DEGENERATE — dropped",
                    fragment.face,
                    fragment.outer_loop.len()
                );
            }
            selections.push(FragmentSelection {
                keep: false,
                flip: false,
            });
            continue;
        }
        let (sample, class, cooriented) = match results[i] {
            Some(r) => r,
            // Defensive: a planner/member bookkeeping miss falls back
            // to the per-fragment path rather than a wrong verdict.
            None => super::fragment_classify_one::sample_and_classify(&ctx, fragment),
        };
        let class = class
            .or_decline(|reason| BoolError::MembershipUndecided {
                point: sample,
                reason,
            })
            .map_err(|error| BoolDiagnostics {
                error: Some(error),
                ..BoolDiagnostics::default()
            })?;
        let own_operand = fragment.face.operand;
        let other_aabbs: &[_] = match own_operand {
            Operand::A => &aabbs_b,
            _ /* B */ => &aabbs_a,
        };
        // Record-side witness votes (PK-494 layer 3): collected per
        // RAY-CLASSIFIED fragment, applied post-loop after per-face
        // outward-sign calibration (the stored orientation flags lie
        // on some construction paths — the ray-verdict consensus
        // recovers each face's honest sign; only minority mismatches
        // under a clear majority get overridden). Scoped to plain
        // In/Out. Members of ACCEPTED propagation components —
        // seeds and audits included — are excluded: their verdicts
        // are component-audited (seed and audit rays verified
        // mutually consistent under flip parity; the rest derive
        // from them), overriding one while its dependents keep
        // seed-derived verdicts is incoherent by construction
        // (PK-512: a thin calibration flipped two wall seed/audit
        // fragments and the assembly declined non-manifold), and
        // each vote's segment-obstruction gate prices a dense
        // surface×segment scan over the multi-wrap walls, which
        // re-created the quadratic merge cost propagation had just
        // removed (measured: len-80 merge 91 s with votes on all
        // fragments).
        // Feeding their vote copies into the sign-calibration
        // consensus would also multiply the seed's one ray verdict
        // by the component size.
        //
        // Collection is OPERAND-A-ONLY like the overrides: a B-side
        // fragment's votes reference operand-A faces, and signs for
        // those keys are never consulted (overrides are A-only and
        // read the B-face signs that A-side votes calibrate) — dead
        // tallies whose obstruction gates priced O(records²) on the
        // tool flanks (each multi-wrap flank fragment carries a vote
        // per wrap record, each vote a dense surface×segment scan).
        if own_operand == Operand::A
            && !component_audited[i]
            && matches!(
                class,
                PointClassification::Inside | PointClassification::Outside
            )
        {
            let votes = crate::record_side_witness::record_votes(
                graph,
                fragment,
                &sample,
                brep_a,
                brep_b,
                other_aabbs,
                tolerance,
            );
            if !votes.is_empty() {
                witness_pending.push((selections.len(), class, cooriented, votes));
            }
        }

        if popkern_core::trace::trace_enabled("cellular") {
            eprintln!(
                "  [sel] {:?} outer={} sample=({:.2},{:.2},{:.2}) class={class:?} co={cooriented:?}",
                fragment.face,
                fragment.outer_loop.len(),
                sample.x,
                sample.y,
                sample.z
            );
        }
        selections.push(selection_for(op, own_operand, class, cooriented));
    }

    super::classify_witness::override_minorities(op, fragments, &witness_pending, &mut selections);
    Ok(selections)
}
