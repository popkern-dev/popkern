//! Remediation-hint mapping for `BoolError` variants.
//!
//! Split out of `error.rs` to keep the parent under the 500-line cap.

use super::error::{BoolError, Remediation, RemediationAction, RemediationContext};

impl BoolError {
    /// Best-fit remediation hint for this error variant.
    ///
    /// Returns a structured [`Remediation`] suggestion derived
    /// purely from the error kind — no access to tolerances or
    /// input geometry is needed. Callers can use this as a default
    /// when the failure site didn't populate its own entry-level
    /// `Remediation`, or to build user-facing error messages.
    ///
    /// §13.4 acceptance criterion: every `BoolError` variant
    /// returns a non-`None` hint, so `remediation_hint()` is a
    /// total function.
    ///
    /// For richer hints that reference a specific tolerance value
    /// or that avoid looping on already-attempted remediations,
    /// use [`BoolError::remediation_hint_with_context`].
    pub fn remediation_hint(&self) -> Remediation {
        self.remediation_hint_with_context(&RemediationContext::default())
    }

    /// Best-fit remediation hint with caller-supplied context.
    ///
    /// When `ctx.tolerance` is `Some`, tolerance-adjusting
    /// remediations include a concrete suggested `value` (e.g. the
    /// current `linear` tolerance multiplied by 10) in addition to
    /// the action and rationale. When `ctx.nudge_attempted`
    /// is `true`, the hint mapping replaces
    /// `RetryWithNudge` with the next-best alternative to
    /// avoid looping — §13.4 "cross-reference with the existing
    /// nudging fallback so suggestions don't loop".
    pub fn remediation_hint_with_context(&self, ctx: &RemediationContext) -> Remediation {
        if let Some(gap) = ctx.gap {
            return Remediation::adjust_tolerance(
                RemediationAction::LooserFit,
                "fit",
                1.1 * gap,
                "Faces of the two bodies nearly touch without meeting. Ask for \
                 a looser fit of at least the distance given to join them, or \
                 move one body so that they meet or stand clear.",
            );
        }
        match self {
            BoolError::NoIntersection => Remediation::new(
                RemediationAction::NoAction,
                "The two solids do not intersect. No boolean result exists \
                 for this operation. If you expected an intersection, verify \
                 that the bodies are positioned as intended — a coordinate \
                 error in one operand is the most common cause.",
            ),
            BoolError::IntersectionFailed { .. } => {
                if ctx.nudge_attempted {
                    // Nudging already tried and failed — suggest
                    // tolerance widening instead, with a concrete value
                    // if the caller provided one.
                    tolerance_bump_hint(
                        ctx,
                        "linear",
                        10.0,
                        "Surface intersection solver failed even after \
                         nudging one face. Try increasing `linear` \
                         tolerance to widen the solver's convergence \
                         envelope, or heal the input to eliminate \
                         near-tangent face pairs.",
                    )
                } else {
                    Remediation::new(
                        RemediationAction::RetryWithNudge,
                        "Surface intersection solver failed. Try \
                         `boolean_with_nudge()` to slightly offset \
                         the geometry and retry, or increase `linear` \
                         tolerance to widen the solver's convergence \
                         envelope.",
                    )
                }
            }
            BoolError::SplitFailed { .. } => tolerance_bump_hint(
                ctx,
                "linear",
                10.0,
                "Face splitting failed — typically caused by an \
                 intersection curve that lies too close to an existing \
                 edge or vertex. Try increasing `linear` tolerance, or \
                 heal the input to snap near-coincident features before \
                 retrying.",
            ),
            BoolError::ClassificationFailed { .. } => {
                if ctx.nudge_attempted {
                    tolerance_bump_hint(
                        ctx,
                        "coincidence",
                        2.0,
                        "Point-in-solid classification failed even after \
                         nudging. Try increasing `coincidence` \
                         tolerance so the multi-ray sampler treats \
                         near-boundary points deterministically, or heal \
                         the input to eliminate near-tangent face pairs.",
                    )
                } else {
                    tolerance_bump_hint(
                        ctx,
                        "coincidence",
                        2.0,
                        "Point-in-solid classification failed for a face \
                         fragment. Try increasing `coincidence` tolerance \
                         so the multi-ray sampler treats near-boundary \
                         points deterministically, or heal the input to \
                         eliminate near-tangent face pairs.",
                    )
                }
            }
            BoolError::MergeFailed { .. } => Remediation::new(
                RemediationAction::HealInput,
                "Assembling the result solid from selected face \
                 fragments failed. This usually indicates non-manifold \
                 topology in the intersection graph. Heal the input \
                 geometry (close gaps, remove duplicate vertices) before \
                 retrying.",
            ),
            BoolError::ValidationFailed(_) => Remediation::new(
                RemediationAction::HealInput,
                "Post-merge validation flagged the result solid as \
                 invalid. The boolean pipeline may have produced slivers, \
                 non-manifold edges, or open loops. Try healing the \
                 result, or retry with tighter tolerances so the merge \
                 phase produces cleaner topology.",
            ),
            BoolError::DegenerateInput(_) => Remediation::new(
                RemediationAction::HealInput,
                "One or both inputs are geometrically degenerate (zero \
                 volume, duplicate vertices, or zero-area faces). Run \
                 the healing pipeline on the inputs before retrying the \
                 boolean.",
            ),
            BoolError::CoincidentFaces { .. } => Remediation::new(
                RemediationAction::Precheck,
                "Faces of the two solids are one place, and nothing tells \
                 how the solids lie there. Move one so that they overlap or \
                 stand clear.",
            ),
            BoolError::CoreError(_) => Remediation::new(
                RemediationAction::HealInput,
                "A core topology or geometry operation failed. This is \
                 usually a sign of invalid input; running the healing \
                 pipeline and re-running validation before retrying the \
                 boolean is the safest first step.",
            ),
            BoolError::Cancelled => Remediation::new(
                RemediationAction::NoAction,
                "The operation was cancelled by the caller via a \
                 cancellation token. No action needed — the input \
                 model is unchanged.",
            ),
            BoolError::AttemptsExhausted(_) => Remediation::new(
                RemediationAction::Precheck,
                "The operation gave up after its limit of attempts. \
                 Combine fewer bodies at once, or in an order that \
                 keeps each step's result simple.",
            ),
            BoolError::OpenShellNotSupported { .. } => Remediation::new(
                RemediationAction::Precheck,
                "At least one input is an open shell / sheet body. \
                 Route through `boolean_with_sheets()` instead of the \
                 standard `boolean()` entry point — the sheet-aware \
                 dispatcher handles the operation matrix for open \
                 shells.",
            ),
            BoolError::InterferenceFailed(_) => {
                if ctx.nudge_attempted {
                    tolerance_bump_hint(
                        ctx,
                        "linear",
                        10.0,
                        "Interference detection failed after nudging. \
                         Try increasing `linear` tolerance so the \
                         BVH-backed query treats near-contact pairs as \
                         overlapping.",
                    )
                } else {
                    Remediation::new(
                        RemediationAction::RetryWithNudge,
                        "Interference detection could not determine whether \
                         the bodies overlap. This is usually a near-tangent \
                         or near-coincident configuration. Try \
                         `boolean_with_nudge()` or increase `linear` \
                         tolerance.",
                    )
                }
            }
            BoolError::SystemError(_) => Remediation::new(
                RemediationAction::Precheck,
                "A system-level resource failure occurred (out of \
                 memory, per-stage iteration limit exceeded). Simplify \
                 the input (fewer faces, decimated NURBS surfaces, \
                 smaller models) and retry.",
            ),
            BoolError::SelfTrimFailed(_) => Remediation::new(
                RemediationAction::NoAction,
                "The self-intersecting region could not be removed and \
                 re-closed. Reduce the offset distance below the \
                 collision reach, or run with the Decline trim policy \
                 to inspect the detected regions.",
            ),
            BoolError::NonManifoldResult { .. } => Remediation::new(
                RemediationAction::NoAction,
                "The bodies touch along an edge or at a point, so the \
                 result would have zero-thickness geometry there. Move \
                 one body so they overlap (or separate them), or make \
                 the contact a shared face. The contact locations are \
                 in the error.",
            ),
            BoolError::SplitIntoBodies { .. } => Remediation::new(
                RemediationAction::NoAction,
                "The result is several bodies touching along an edge or \
                 at a point, which one body cannot hold. Ask for the \
                 bodies (the operation's bodies form), or for one \
                 general body that keeps the contacts.",
            ),
            BoolError::GeneralBodyDeclined { .. } => Remediation::new(
                RemediationAction::NoAction,
                "The touching pieces could not be joined into one body \
                 at their contacts. Ask for them as separate bodies, or \
                 move one body so they overlap or separate.",
            ),
            BoolError::UnsupportedBodyKind { .. } => Remediation::new(
                RemediationAction::NoAction,
                "One input is not a kind of body this operation takes \
                 (an open sheet where a solid is needed). Close or \
                 thicken it, or use the sheet operation instead.",
            ),
            BoolError::TooManyBodies { .. } => Remediation::new(
                RemediationAction::NoAction,
                "Too many bodies for one operation. Combine some first \
                 (union groups of them), then run it on the results.",
            ),
            BoolError::RelationUndecided { .. } => Remediation::new(
                RemediationAction::RetryWithNudge,
                "The bodies only touch, or cross where no intersection \
                 was found, so it is unknown whether one lies inside the \
                 other. Move one body slightly so they clearly overlap \
                 or clearly separate.",
            ),
            BoolError::MembershipUndecided { .. } => Remediation::new(
                RemediationAction::HealInput,
                "It is unknown whether a point lies inside one of the bodies, \
                 which happens when its faces do not close. Check and heal \
                 the bodies.",
            ),
            BoolError::HalfCutCurves { .. }
            | BoolError::CurveGaveOut { .. }
            | BoolError::CurveNotCut { .. } => Remediation::new(
                RemediationAction::RetryWithNudge,
                "The curve where the bodies meet could not be followed all \
                 the way, which happens where it passes beside a tip or \
                 where the bodies nearly touch. Move one body slightly.",
            ),
            BoolError::UnmatchedSide { .. } | BoolError::VerticesUndecided { .. } => {
                Remediation::new(
                    RemediationAction::RetryWithNudge,
                    "The pieces kept for the result do not match up along an \
                 edge there, which happens where the bodies nearly touch or \
                 nearly share a face. Move one body slightly, or line the \
                 faces up exactly.",
                )
            }
            BoolError::FitTooLarge { .. } => Remediation::new(
                RemediationAction::Precheck,
                "The looser fit would swallow an edge or a wall. Ask for no \
                 more than the distance the error names, or move the body so \
                 the faces meet.",
            ),
            BoolError::VertexIdentityDefect { .. } => Remediation::new(
                RemediationAction::RetryWithNudge,
                "The result holds copies of one point or edge that could \
                 not be joined. Move one body slightly so the operands \
                 meet more clearly there.",
            ),
            BoolError::NudgeNotReturned { .. } => Remediation::new(
                RemediationAction::Precheck,
                "The bodies meet at a place no small move gets past. Move \
                 one body so the faces clearly cross or clearly clear each \
                 other there.",
            ),
            BoolError::UndecidedContact { .. } => Remediation::new(
                RemediationAction::RetryWithNudge,
                "Two faces meet at a point within the tolerance where it \
                 cannot be decided whether they touch or cross. Move one \
                 body so the faces clearly cross or clearly clear each \
                 other there.",
            ),
        }
    }
}

/// Build an `IncreaseTolerance` remediation, populating the concrete
/// suggested value from `ctx.tolerance` when available. The factor
/// controls how much the current value is scaled up — 10× is the
/// default for linear failures, 2× for coincidence.
fn tolerance_bump_hint(
    ctx: &RemediationContext,
    parameter: &str,
    factor: f64,
    rationale: &str,
) -> Remediation {
    let suggested = ctx.tolerance.map(|t| match parameter {
        "linear" => t.linear() * factor,
        "angular" => t.angular() * factor,
        "parametric" => t.parametric_base() * factor,
        "coincidence" => t.linear() * 10.0 * factor,
        _ => t.linear() * factor,
    });
    Remediation {
        action: RemediationAction::IncreaseTolerance,
        parameter: Some(parameter.to_string()),
        value: suggested,
        rationale: rationale.to_string(),
    }
}
