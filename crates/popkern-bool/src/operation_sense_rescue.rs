//! Mixed-material-sense boolean rescue (PK-478 stage 4).
//!
//! Orchestrates [`super::execute_boolean_pipeline`]: the primary run
//! is untouched, a failed MIXED-sense pair is retried once with its
//! inward operand reversed, and the rescue is accepted only when the
//! served body passes the interior-divergence tear check. See the
//! function doc and docs/architecture/pk478-sense-aware-merge.md.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::execute_boolean_pipeline;
use crate::cancellation::CancellationToken;
use crate::error::{BoolError, BoolOperation, PhaseMetric};
use crate::options::NonManifoldPolicy;
use crate::progress::ProgressReporter;

/// Execute a boolean with full pipeline knobs: telemetry, cancellation,
/// and progress reporting.
///
/// Appends a [`PhaseMetric`] after each stage that runs to completion,
/// polls `cancel` between stages, and notifies `progress` (if any)
/// after each stage with a [`ProgressEvent`]. Returns
/// [`BoolError::Cancelled`] as soon as a cancellation is observed;
/// the input model is unchanged.
#[allow(clippy::too_many_arguments)]
pub(crate) fn execute_boolean_full(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    cancel: Option<&CancellationToken>,
    progress: Option<&mut dyn ProgressReporter>,
    policy: NonManifoldPolicy,
    boxes: Option<super::OperandBoxes<'_>>,
) -> Result<BRep, BoolError> {
    execute_boolean_touches(
        op,
        a,
        b,
        tolerance,
        metrics,
        cancel,
        progress,
        policy,
        boxes,
        &[],
    )
    .map(|(body, _)| body)
}

/// [`execute_boolean_full`] with construction's touches beside the
/// body: where the operands touch, for the general policy's glue
/// (`general::glue_at_touches`). `held` are the contacts the operands
/// held themselves before they entered as pieces (a general operand
/// taken apart, `general::held_contacts`): touches no face pair of the
/// two finds, read with construction's (W3e).
#[allow(clippy::too_many_arguments)]
pub(crate) fn execute_boolean_touches(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    cancel: Option<&CancellationToken>,
    progress: Option<&mut dyn ProgressReporter>,
    policy: NonManifoldPolicy,
    boxes: Option<super::OperandBoxes<'_>>,
    held: &[popkern_core::geometry::Point3],
) -> Result<(BRep, crate::contact_curves::Touches), BoolError> {
    crate::kind_gate::require_size_box(&[a, b])?;
    let routes = execute_boolean_routes(
        op, a, b, tolerance, metrics, cancel, progress, policy, boxes,
    );
    let (served, touches) = match routes {
        Ok(served) => served,
        // A union of operands that only touch fails inside the pipeline
        // as often as not (the contact is a tangency or an edge lying
        // on a face): say where they touch instead (PK-964, D1).
        // Under the split policy a non-manifold verdict asks for the
        // same thing: the touching bodies, side by side.
        Err(e)
            if op == BoolOperation::Union
                && !matches!(e, BoolError::Cancelled)
                && (policy.serves() || !matches!(e, BoolError::NonManifoldResult { .. })) =>
        {
            let Some(contacts) = super::empty::touching_union_contacts(a, b, tolerance) else {
                return Err(e);
            };
            // A recorded rung (decision registry, the relation of bodies
            // meeting in no curve): the pipeline's decline, answered by
            // where the operands touch.
            popkern_core::decision::emit(crate::decision::BoolDecision::TouchingUnionAnswer {
                declined: e,
            });
            // Split: the union of bodies that only touch is the two
            // bodies side by side, meeting at the contacts.
            return match policy {
                NonManifoldPolicy::Decline => Err(BoolError::NonManifoldResult { contacts }),
                NonManifoldPolicy::SplitToManifold | NonManifoldPolicy::General => {
                    let side_by_side = super::helpers::combine_breps(a.clone(), b.clone())?;
                    crate::postprocess::split_pieces::accept_split(
                        side_by_side,
                        &contacts,
                        tolerance,
                        policy,
                    )
                    .map(|body| {
                        (
                            body,
                            crate::contact_curves::Touches {
                                contacts,
                                ..Default::default()
                            },
                        )
                    })
                }
            };
        }
        Err(e) => return Err(e),
    };
    let mut touches = touches;
    touches.points.extend_from_slice(held);
    answer_contacts(served, &touches, tolerance, policy).map(|(body, contacts)| {
        touches.contacts = contacts;
        (body, touches)
    })
}

/// A served result as it is when it touches itself nowhere; else,
/// where it does (two vertices or two edges in one place: bodies meeting
/// along an edge or at a point; two shells meeting anywhere; one shell
/// touching itself), declined with the contacts or split under the
/// serving policies (PK-964, D1). Every route's served body answers
/// here: the two-operand pipeline and the partition's selection alike
/// (PK-1181). Beside the body, where its pieces touch (empty where it
/// touches nowhere): what piece serving decides by.
pub(crate) fn answer_contacts(
    served: BRep,
    touches: &crate::contact_curves::Touches,
    tolerance: &Tolerance,
    policy: NonManifoldPolicy,
) -> Result<(BRep, Vec<crate::error::NonManifoldContact>), BoolError> {
    // A face whose loops touch at a vertex is one disc there, its
    // boundary one loop through the vertex twice: canonical form, so the
    // neighbourhoods below read the pinch use as the manifold it is
    // (PK-1129).
    let mut served = crate::postprocess::thin_pieces::drop_thin_shells(served, tolerance);
    served.join_loops_sharing_vertices();
    // Canonical form: a face whose two runs through a pinch vertex each
    // bound a piece is two faces (tangency design §6.2, audit G3).
    let parted = served.split_faces_at_pinches();
    if parted > 0 {
        popkern_core::decision::emit(crate::decision::BoolDecision::PinchFaceSplit {
            faces: parted,
        });
    }
    crate::postprocess::zero_thickness::repair_identity_copies(&mut served);
    if popkern_core::trace::trace_enabled("contacts") {
        crate::postprocess::zero_thickness::trace_findings(&served, tolerance);
    }
    // Construction's touches on no record, each a vertex on every face
    // and edge holding it in a reading copy, two in one place: the
    // contact is read from the topology (tangency design §4.8, W3b);
    // the served body stays as built.
    let marked = marked_with(&served, touches)?;
    let contacts = crate::postprocess::zero_thickness::zero_thickness_contacts(&marked, tolerance)?;
    // A pinch the operands' tangent crossings make that the topology does
    // not hold: an arm of the crossing was lost and a wedge with it, so
    // the body is wrong under every policy (PK-1409).
    let held: Vec<_> = contacts.iter().chain(&touches.contacts).cloned().collect();
    let unmet = super::tangent_pinch::unmet(&touches.pinches, &held);
    if !unmet.is_empty() {
        popkern_core::decision::emit(crate::decision::BoolDecision::TangentPinchUnmet {
            unmet: unmet.clone(),
        });
        let contacts = contacts.into_iter().chain(unmet).collect();
        return Err(BoolError::NonManifoldResult { contacts });
    }
    if contacts.is_empty() {
        // Construction split the pieces itself, where they meet carried
        // beside them (the complex's split plan): already accepted.
        if !touches.contacts.is_empty() {
            return Ok((served, touches.contacts.clone()));
        }
        validate_no_missed_contact(&served, tolerance);
        return Ok((served, contacts));
    }
    match policy {
        NonManifoldPolicy::Decline => Err(BoolError::NonManifoldResult { contacts }),
        NonManifoldPolicy::SplitToManifold | NonManifoldPolicy::General => {
            // The contact's vertex loops were the reading's: a split
            // piece keeps none (no stray vertex where it touched the
            // other), and the general glue makes the contact's vertex
            // itself, as it did before construction marked it (naming
            // scheme 5 named the pieces before the glue).
            crate::postprocess::split_pieces::accept_split(served, &contacts, tolerance, policy)
                .map(|body| (body, contacts))
        }
    }
}

/// `body` with a vertex at each of `touches` on every face and edge of
/// it holding the touch (`BRep::mark_contact_point`): two in one place
/// where both touching faces survive; one alone (the result kept one of
/// the touching faces) is no touch and makes nothing.
pub(crate) fn marked_with<'a>(
    body: &'a BRep,
    touches: &crate::contact_curves::Touches,
) -> Result<std::borrow::Cow<'a, BRep>, BoolError> {
    if touches.curves.is_empty() && touches.points.is_empty() {
        // Nothing to mark: the body is its own reading (no copy per
        // boolean of the whole body, PK-1329).
        return Ok(std::borrow::Cow::Borrowed(body));
    }
    let mut marked = body.clone();
    for c in &touches.curves {
        // A curve core cannot imprint yet (a closed one cutting a
        // sphere's face into a cap round its pole: "singular-encircling-
        // loop") is left unmarked, recorded: the search still reads that
        // contact (temporary containment until the imprint handles a loop
        // round a chart singularity).
        let mut trial = marked.clone();
        match trial.mark_contact_curve(c) {
            Ok(_) => marked = trial,
            Err(error) => {
                popkern_core::decision::emit(crate::decision::BoolDecision::ContactCurveUnmarked {
                    error,
                })
            }
        }
    }
    for &p in &touches.points {
        marked
            .mark_contact_point(p)
            .map_err(|e| BoolError::MergeFailed {
                stage: "contact vertex".into(),
                reason: format!("the touch at {p:?}: {e}"),
            })?;
    }
    Ok(std::borrow::Cow::Owned(marked))
}

/// The post-construction searches as a validator (tangency design
/// §4.8 item 5, W3e): where the topology construction marked holds no
/// contact, two shells touching (`shell_contacts`) or one shell touching
/// itself where none of its topology stands (`self_contacts`, PK-1155)
/// is a touch construction missed, recorded as a `MissedContact` shadow
/// line. It decides nothing: the contact is construction's, read from
/// its topology, and the searches run only where shadow lines are
/// written (the corpus oracle), since in production they would cost the
/// whole search on every contact-free result to change no answer.
pub(crate) fn validate_no_missed_contact(served: &BRep, tolerance: &Tolerance) {
    if !crate::complex_shadow::log_enabled() {
        return;
    }
    let shell = crate::postprocess::shell_contact::shell_contacts(served, tolerance);
    let (search, contacts) = if shell.is_empty() {
        (
            crate::decision::MissedContactSearch::SelfContact,
            crate::postprocess::self_contact::self_contacts(served, tolerance),
        )
    } else {
        (crate::decision::MissedContactSearch::Shell, shell)
    };
    if !contacts.is_empty() {
        popkern_core::decision::emit(crate::decision::BoolDecision::MissedContact {
            search,
            contacts,
        });
    }
}

/// The primary pipeline, then the mixed-sense rescue.
#[allow(clippy::too_many_arguments)]
fn execute_boolean_routes(
    op: BoolOperation,
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    metrics: &mut Vec<PhaseMetric>,
    cancel: Option<&CancellationToken>,
    progress: Option<&mut dyn ProgressReporter>,
    policy: NonManifoldPolicy,
    boxes: Option<super::OperandBoxes<'_>>,
) -> Result<(BRep, crate::contact_curves::Touches), BoolError> {
    // PK-478 stage 4: MIXED-sense rescue retry. A mixed operand pair
    // (one majority-inward — every blend-rebuilt body; one
    // majority-outward — sweep/extrude output) has walks that
    // traverse every shared edge in the same 3D direction; loops
    // mixing shared and operand-own edges then wrong-twin and the
    // assembly gapes or strands (measured: one-pitch crest-band
    // gaps, half-claimed strands). The primary run stays UNTOUCHED —
    // matched pairs and every historically-serving mixed pair are
    // byte-identical — and only a FAILED mixed pair is retried with
    // its inward operand reversed to outward
    // (`reverse_body_orientation`, pcurve-correct since PK-475;
    // registration is loop-covariant since the audit-first
    // graph_build, which is what dissolved the measured reversal
    // falsification). The rescue is accepted only when the served
    // body passes the interior-divergence tear check on top of the
    // pipeline's own validation: at degraded tolerance a rescued
    // assembly can serve a validator-clean TORN body (measured:
    // torus-box at 1e-2 — 9 faces, 193 open mesh edges, 22% of the
    // true volume, 4 torn edges at the calibrated 5x-linear
    // threshold); the honest primary decline is served instead.
    // `component_material_sense` is a majority statistic seeded per
    // body; `None` (degenerate sampling) disables the rescue. It walks
    // the whole body, and only a FAILED primary reads it, so it runs
    // on the operand copies after the failure (PK-804: computed up
    // front it was 7.6 ms of a 47 ms slot cut on a 255-face disc). The
    // copies are taken after the failure too (PK-815: 0.3 ms a cut).

    // `progress` is consumed by the primary run; the rescue run is
    // internal and reports no progress.
    let primary = execute_boolean_pipeline(
        op, a, b, tolerance, metrics, cancel, progress, policy, boxes,
    );
    let err = match primary {
        Ok(result) => return Ok(result),
        Err(BoolError::Cancelled) => return Err(BoolError::Cancelled),
        // A non-manifold verdict is about the result, not the senses.
        Err(e @ BoolError::NonManifoldResult { .. }) => return Err(e),
        Err(e) => e,
    };
    let (mut ra, mut rb) = (a.clone(), b.clone());
    let sense_of = |body: &BRep| {
        body.faces
            .iter()
            .next()
            .and_then(|(fh, _)| body.component_material_sense(fh))
    };
    let (sa, sb) = (sense_of(&ra), sense_of(&rb));
    let mixed = {
        use popkern_core::validation::MaterialSense::{FoldedInward, FoldedOutward};
        matches!(
            (sa, sb),
            (Some(FoldedInward), Some(FoldedOutward)) | (Some(FoldedOutward), Some(FoldedInward))
        )
    };
    if !mixed {
        return Err(err);
    }
    {
        use popkern_core::validation::MaterialSense;
        if sa == Some(MaterialSense::FoldedInward) {
            ra.reverse_body_orientation();
        } else {
            rb.reverse_body_orientation();
        }
    }
    if popkern_core::trace::trace_enabled("boolean") {
        eprintln!(
            "  [exec] mixed-sense pair declined ({err}); retrying with the inward operand reversed"
        );
    }
    match execute_boolean_pipeline(
        op,
        &ra,
        &rb,
        tolerance,
        &mut Vec::new(),
        cancel,
        None,
        policy,
        None,
    ) {
        Ok((rescued, touches)) => {
            // Tear bar: a divergence at 1% of the body extent is a
            // feature-scale hole, not an approximation band
            // (measured: the coarse torus-box lie reads 2.7% of its
            // diagonal on all four torn edges, while the rescued
            // thread cut's legitimate helical SSI band peaks at 0.1%
            // of its body). The 5x-linear floor keeps tiny bodies
            // from noise rejections and alone rejects the measured
            // coarse lie.
            let diag = {
                let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
                for (_, v) in &rescued.vertices {
                    let p = v.position;
                    for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                        lo[i] = lo[i].min(c);
                        hi[i] = hi[i].max(c);
                    }
                }
                if rescued.vertices.is_empty() {
                    0.0
                } else {
                    ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2))
                        .sqrt()
                }
            };
            let tear_threshold = (0.01 * diag).max(5.0 * tolerance.linear_at_least(1e-9));
            let tears = rescued.find_tessellation_non_manifold_edges(16, tear_threshold);
            if tears.is_empty() {
                if popkern_core::trace::trace_enabled("boolean") {
                    eprintln!("  [exec] mixed-sense rescue serves (tear check clean)");
                }
                Ok((rescued, touches))
            } else {
                if popkern_core::trace::trace_enabled("boolean") {
                    let worst = tears
                        .iter()
                        .map(|r| r.max_divergence)
                        .fold(0.0_f64, f64::max);
                    eprintln!(
                        "  [exec] mixed-sense rescue REJECTED: {} torn edge(s), worst divergence {worst:.3e}; serving the primary decline",
                        tears.len()
                    );
                    for t in &tears {
                        eprintln!(
                            "    [tear] edge {:?} faces ({:?},{:?}) divergence {:.3e} at ({:.4},{:.4},{:.4})",
                            t.edge,
                            t.face_a,
                            t.face_b,
                            t.max_divergence,
                            t.location.x,
                            t.location.y,
                            t.location.z
                        );
                    }
                }
                Err(err)
            }
        }
        Err(_) => Err(err),
    }
}
