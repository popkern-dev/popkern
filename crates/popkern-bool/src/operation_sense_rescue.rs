//! Mixed-material-sense boolean rescue (PK-478 stage 4).
//!
//! Orchestrates [`super::execute_boolean_pipeline`]: the primary run
//! is untouched, a failed MIXED-sense pair is retried once with its
//! inward operand reversed, and the rescue is accepted only when the
//! served body passes the interior-divergence tear check. See the
//! function doc and docs/architecture/pk478-sense-aware-merge.md.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use popkern_core::attempt::Climb;

use super::execute_boolean_pipeline;
use crate::cancellation::CancellationToken;
use crate::error::{BoolError, BoolOperation, MergeFault, PhaseMetric};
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

popkern_core::ladder! {
    /// How two operands are combined.
    pub(crate) enum RouteRung: "boolean route" {
        /// The staged pipeline.
        Pipeline => "boolean pipeline",
        /// A union of operands that only touch, which fails inside the
        /// pipeline as often as not (the contact is a tangency or an edge
        /// lying on a face): where they touch (PK-964, D1).
        Touching => "touching operands side by side",
    }
}

popkern_core::ladder! {
    /// Which way the pipeline's operands face. The reversed pair is the
    /// same two solids, so its answer is as good.
    pub(crate) enum SenseRung: "operand senses", equal {
        /// As the caller gave them.
        AsGiven => "as given",
        /// A pair of mixed senses with its inward operand turned out.
        InwardReversed => "inward operand reversed",
    }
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
    crate::operand_record::record(op, a, b);
    let mut progress = progress;
    let mut declined: Option<BoolError> = None;
    let mut climb = Climb::new(&RouteRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            RouteRung::Pipeline => {
                let served = execute_boolean_senses(
                    op,
                    a,
                    b,
                    tolerance,
                    metrics,
                    cancel,
                    progress.take(),
                    policy,
                    boxes,
                );
                match served {
                    Ok((body, mut touches)) => {
                        touches.points.extend_from_slice(held);
                        let answered = answer_contacts(body, &touches, tolerance, policy);
                        return climb.settle(answered).map(|(body, contacts)| {
                            touches.contacts = contacts;
                            (body, touches)
                        });
                    }
                    // Under the split policy a non-manifold verdict asks
                    // where the operands touch: the touching bodies, side
                    // by side.
                    Err(e)
                        if op == BoolOperation::Union
                            && !matches!(e, BoolError::Cancelled)
                            && (policy.serves()
                                || !matches!(e, BoolError::NonManifoldResult { .. })) =>
                    {
                        climb.declined(e.clone());
                        declined = Some(e);
                    }
                    Err(e) => return climb.settle(Err(e)),
                }
            }
            RouteRung::Touching => {
                let Some(contacts) = super::empty::touching_union_contacts(a, b, tolerance) else {
                    climb.skipped("the operands do not only touch");
                    continue;
                };
                if let Some(declined) = declined.take() {
                    climb.line(crate::decision::BoolDecision::TouchingUnionAnswer { declined });
                }
                return climb.settle(side_by_side(a, b, contacts, tolerance, policy));
            }
        }
    }
    Err(declined.unwrap_or_else(|| climb.exhausted().into()))
}

/// The union of bodies that only touch: the two side by side, meeting at
/// `contacts`; declined with them where the policy serves one manifold
/// body.
fn side_by_side(
    a: &BRep,
    b: &BRep,
    contacts: Vec<crate::error::NonManifoldContact>,
    tolerance: &Tolerance,
    policy: NonManifoldPolicy,
) -> Result<(BRep, crate::contact_curves::Touches), BoolError> {
    match policy {
        NonManifoldPolicy::Decline => Err(BoolError::NonManifoldResult { contacts }),
        NonManifoldPolicy::SplitToManifold | NonManifoldPolicy::General => {
            let both = super::helpers::combine_breps(a.clone(), b.clone())?;
            let body =
                crate::postprocess::split_pieces::accept_split(both, &contacts, tolerance, policy)?;
            let touches = crate::contact_curves::Touches {
                contacts,
                ..Default::default()
            };
            Ok((body, touches))
        }
    }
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
        marked.mark_contact_point(p).map_err(|e| {
            BoolError::MergeFailed(MergeFault::Touch {
                at: p,
                why: Box::new(e),
            })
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
        let mut own = crate::postprocess::self_contact::self_contacts(served, tolerance);
        own.retain(|c| !served.is_one_neighbourhood_at(&c.location));
        (crate::decision::MissedContactSearch::SelfContact, own)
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

/// A combined body with construction's touches.
type Combined = Result<(BRep, crate::contact_curves::Touches), BoolError>;

/// The pipeline on the operands as given, then a pair of mixed senses
/// again with its inward operand reversed.
///
/// A mixed pair (one operand majority-inward, as every blend-rebuilt body
/// is; one majority-outward, sweep output) has walks that traverse every
/// shared edge in the same 3D direction; loops mixing shared and
/// operand-own edges then wrong-twin and the assembly gapes or strands
/// (PK-478). The pair is run as given first, so matched pairs and every
/// mixed pair that serves are untouched. `component_material_sense` walks
/// the whole body and the reversal copies it, so both wait for the
/// failure (PK-804, PK-815).
#[allow(clippy::too_many_arguments)]
fn execute_boolean_senses(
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
    let mut progress = progress;
    in_either_sense(a, b, tolerance, |rung, a, b| match rung {
        SenseRung::AsGiven => execute_boolean_pipeline(
            op,
            a,
            b,
            tolerance,
            metrics,
            cancel,
            progress.take(),
            policy,
            boxes,
        ),
        // Internal: it reports no progress and no metrics, and the boxes
        // are the given operands'.
        SenseRung::InwardReversed => execute_boolean_pipeline(
            op,
            a,
            b,
            tolerance,
            &mut Vec::new(),
            cancel,
            None,
            policy,
            None,
        ),
    })
}

/// The first answer of `run` over the operands as given and, for a pair
/// of mixed senses, turned to face one way.
fn in_either_sense(
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
    mut run: impl FnMut(SenseRung, &BRep, &BRep) -> Combined,
) -> Combined {
    let mut declined: Option<BoolError> = None;
    let mut climb = Climb::new(&SenseRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            SenseRung::AsGiven => match run(rung, a, b) {
                // A non-manifold verdict is about the result, not the
                // senses.
                Err(e)
                    if !matches!(
                        e,
                        BoolError::Cancelled | BoolError::NonManifoldResult { .. }
                    ) =>
                {
                    climb.declined(e.clone());
                    declined = Some(e);
                }
                settled => return climb.settle(settled),
            },
            SenseRung::InwardReversed => {
                let Some((ra, rb)) = with_inward_reversed(a, b) else {
                    climb.skipped("the operands face one way");
                    continue;
                };
                match run(rung, &ra, &rb) {
                    Ok((body, touches)) => match torn(&body, tolerance) {
                        None => {
                            climb.served();
                            return Ok((body, touches));
                        }
                        Some(torn) => climb.declined(torn),
                    },
                    Err(BoolError::Cancelled) => return climb.settle(Err(BoolError::Cancelled)),
                    Err(e) => {
                        climb.declined(e.clone());
                        declined.get_or_insert(e);
                    }
                }
            }
        }
    }
    Err(declined.unwrap_or_else(|| climb.exhausted().into()))
}

/// The operands both facing out, when one faces in and the other out:
/// the inward one reversed (`reverse_body_orientation`, pcurve-correct
/// since PK-475). `None` for a pair of one sense, or one whose sense
/// cannot be read.
fn with_inward_reversed(a: &BRep, b: &BRep) -> Option<(BRep, BRep)> {
    use popkern_core::validation::MaterialSense::{FoldedInward, FoldedOutward};
    let sense_of = |body: &BRep| {
        let (face, _) = body.faces.iter().next()?;
        body.component_material_sense(face)
    };
    let (mut a, mut b) = (a.clone(), b.clone());
    match (sense_of(&a)?, sense_of(&b)?) {
        (FoldedInward, FoldedOutward) => a.reverse_body_orientation(),
        (FoldedOutward, FoldedInward) => b.reverse_body_orientation(),
        _ => return None,
    }
    Some((a, b))
}

/// A reversed pair's result whose faces do not meet along some edges.
#[derive(Debug, Clone, Copy, PartialEq)]
struct TornResult {
    /// The edges.
    edges: usize,
    /// The widest gap between the two faces of one.
    worst: f64,
}

impl std::fmt::Display for TornResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} torn edge(s), the widest open {:.3e}",
            self.edges, self.worst
        )
    }
}

/// Whether `body` is torn: at a coarse tolerance the reversed pair can
/// assemble a body that validates and is not closed (measured: a torus
/// and box at 1e-2, 22% of the true volume, 4 torn edges).
///
/// A divergence at 1% of the body's extent is a feature-scale hole, not
/// an approximation band (measured: the coarse torus-box reads 2.7% of
/// its diagonal on all four, while a thread cut's legitimate helical band
/// peaks at 0.1%). The floor of five tolerances keeps tiny bodies from
/// noise rejections and alone rejects the measured coarse case.
fn torn(body: &BRep, tolerance: &Tolerance) -> Option<TornResult> {
    let points: Vec<_> = body.vertices.values().map(|v| v.position).collect();
    let diagonal =
        popkern_core::geometry::intersection::surface_subdivision::Aabb::from_points(&points)
            .map_or(0.0, |b| (b.max - b.min).length());
    let threshold = (0.01 * diagonal).max(5.0 * tolerance.linear_at_least(1e-9));
    let tears = body.find_tessellation_non_manifold_edges(16, threshold);
    (!tears.is_empty()).then(|| TornResult {
        edges: tears.len(),
        worst: tears.iter().map(|t| t.max_divergence).fold(0.0, f64::max),
    })
}

#[cfg(test)]
#[path = "operation_sense_tests.rs"]
mod tests;
