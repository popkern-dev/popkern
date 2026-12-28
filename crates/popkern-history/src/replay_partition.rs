//! Replay of the two-operand boolean and the partition's features
//! (design: operations on the cell complex, 5.4): a split keeping the
//! pieces a rule selects, an N-ary boolean, an imprint. Each consumes
//! its tools.

use popkern_bool::ops::imprint::{ImprintOptions, imprint_with_options};
use popkern_bool::{BoolError, BoolOptions};
use popkern_core::naming::Minting;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::error::ReplayError;
use crate::failure::FeatureFailure;
use crate::feature::{Feature, PieceRule};
use crate::replay_report::FeatureEvidence;
use crate::replay_side_effects::ExecuteSideEffects;
use crate::working_bodies::WorkingBodies;

/// Replay a two-operand boolean `feature` on `brep`.
pub(crate) fn execute_boolean(
    brep: &mut BRep,
    feature: &Feature,
    minting: Minting,
    _tolerance: &Tolerance,
    body_breps: &WorkingBodies,
) -> Result<ExecuteSideEffects, ReplayError> {
    let Feature::Boolean {
        operation,
        tool_body,
        non_manifold,
        fit,
    } = feature
    else {
        return Err(failed_with("boolean", "not a boolean feature".into()));
    };
    let tool_brep = body_breps.get(tool_body).cloned().ok_or_else(|| {
        failed_with(
            "boolean",
            format!("tool body {tool_body:?} not found").into(),
        )
    })?;
    let options = BoolOptions {
        non_manifold: *non_manifold,
        fit: *fit,
    };
    // The boolean's decisions go to the replay step's scope around this
    // feature (docs/architecture/decision-records.md §8).
    let operation_of_set = crate::replay::replay_fns::to_bool_operation(*operation);
    let target = brep.clone();
    let tool = tool_brep.clone();
    let bodies = match minting.by_matching() {
        Some(minting) => popkern_bool::boolean_bodies_by_matching(
            operation_of_set,
            target,
            tool,
            &options,
            minting,
        ),
        None => popkern_bool::boolean_bodies(operation_of_set, target, tool, &options),
    }
    .map_err(|e| {
        let op = format!("{operation:?}").to_lowercase();
        let failure = FeatureFailure::boolean(&op, &e).over(&e, &[brep, &tool_brep]);
        failed_with("boolean", failure.into())
    })?;
    Ok(ExecuteSideEffects {
        consumed_bodies: vec![*tool_body],
        evidence: FeatureEvidence::empty(),
        written_bodies: Vec::new(),
        served_bodies: bodies,
        imprinted: Vec::new(),
    })
}

/// Replay `feature` (a split, N-ary boolean or imprint) on `brep`.
pub(crate) fn execute(
    brep: &mut BRep,
    feature: &Feature,
    minting: Minting,
    tolerance: &Tolerance,
    body_breps: &WorkingBodies,
) -> Result<ExecuteSideEffects, ReplayError> {
    let (label, tools) = match feature {
        Feature::Split { tools, .. } => ("split", tools.clone()),
        Feature::NaryBoolean { tools, .. } => ("nary_boolean", tools.clone()),
        Feature::Imprint { tool, .. } => ("imprint", vec![*tool]),
        _ => return Err(failed_with("partition", "not a partition feature".into())),
    };
    let tool_breps: Vec<BRep> = tools
        .iter()
        .map(|id| {
            body_breps
                .get(id)
                .cloned()
                .ok_or_else(|| failed_with(label, format!("tool body {id:?} not found").into()))
        })
        .collect::<Result<_, _>>()?;
    let refs: Vec<&BRep> = tool_breps.iter().collect();
    // The operation's decisions go to the replay step's scope around
    // this feature (docs/architecture/decision-records.md §8).
    let outcome = (|| {
        let mut classes = Vec::new();
        let (result, touching_pieces) = match feature {
            Feature::Split { keep, .. } => (split(brep, &refs, keep, tolerance)?, false),
            Feature::NaryBoolean {
                expr,
                non_manifold,
                fit,
                ..
            } => {
                let mut bodies = vec![&*brep];
                bodies.extend_from_slice(&refs);
                let options = BoolOptions {
                    non_manifold: *non_manifold,
                    fit: *fit,
                };
                let served =
                    popkern_bool::nary_boolean_bodies(&bodies, expr, &options).map_err(|e| {
                        let failure = FeatureFailure::boolean(label, &e).over(&e, &bodies);
                        failed_with(label, failure.into())
                    })?;
                all_solids(label, served)?
            }
            Feature::Imprint { fit, shortest, .. } => {
                let mut options = ImprintOptions {
                    reach: *fit,
                    ..ImprintOptions::default()
                };
                options.shortest = shortest.unwrap_or(options.shortest);
                let imprinted = imprint_with_options(brep, &tool_breps[0], &options)
                    .map_err(|e| failed(label, &e))?;
                classes = imprinted.classes;
                (imprinted.imprinted_target, false)
            }
            _ => return Err(failed_with(label, "not a partition feature".into())),
        };
        Ok::<_, ReplayError>((result, touching_pieces, classes))
    })();
    let (mut result, touching_pieces, classes) = outcome?;
    if let Some(minting) = minting.by_matching() {
        popkern_bool::name_by_matching(&mut result, brep, &refs, tolerance, minting);
    }
    // Named as one, then served as its pieces: a split serves a body
    // per kept piece, an N-ary boolean a body per touching piece
    // (PK-1120); an imprint changes its body in place.
    let served_bodies = match feature {
        Feature::Imprint { .. } => {
            *brep = result;
            Vec::new()
        }
        Feature::Split { .. } => {
            let pieces =
                popkern_bool::pieces::piece_bodies(&result).map_err(|e| failed(label, &e))?;
            pieces.into_iter().map(|p| p.after(&result)).collect()
        }
        _ if touching_pieces => result
            .piece_bodies()
            .map_err(|e| failed_with(label, format!("{e}").into()))?
            .into_iter()
            .map(|p| p.after(&result))
            .collect(),
        _ => vec![result],
    };
    Ok(ExecuteSideEffects {
        consumed_bodies: tools,
        evidence: FeatureEvidence::empty(),
        written_bodies: Vec::new(),
        served_bodies,
        imprinted: classes,
    })
}

/// `target` cut by `tools`, the pieces `keep` selects as one body of
/// several solids (named as one, then served as a body per piece).
fn split(
    target: &BRep,
    tools: &[&BRep],
    keep: &PieceRule,
    tolerance: &Tolerance,
) -> Result<BRep, ReplayError> {
    let cut = popkern_bool::split(target, tools).map_err(|e| failed("split", &e))?;
    let bodies: Vec<&BRep> = cut.pieces.iter().map(|p| &p.body).collect();
    let inside: Vec<popkern_bool::BodySet> = cut.pieces.iter().map(|p| p.inside_tools).collect();
    let membership = Some((inside.as_slice(), tools.len()));
    let kept = crate::feature_pieces::select_pieces("split", keep, &bodies, membership, tolerance)
        .map_err(|e| failed_with("split", e))?;
    let mut pieces = cut
        .pieces
        .into_iter()
        .enumerate()
        .filter(|(i, _)| kept.contains(i));
    let Some((_, first)) = pieces.next() else {
        return Err(failed_with("split", "no piece kept".into()));
    };
    pieces.try_fold(first.body, |body, (_, piece)| {
        together(body, piece.body).map_err(|e| failed("split", &e))
    })
}

/// Bodies served for one feature (split manifold pieces that touch)
/// as one body of several solids, to be named as one; `true` when
/// there were several, to be served again as their pieces.
fn all_solids(label: &str, bodies: Vec<BRep>) -> Result<(BRep, bool), ReplayError> {
    let several = bodies.len() > 1;
    let mut bodies = bodies.into_iter();
    let Some(first) = bodies.next() else {
        return Err(failed_with(label, "no body served".into()));
    };
    let body = bodies.try_fold(first, |body, piece| {
        together(body, piece).map_err(|e| failed(label, &e))
    })?;
    Ok((body, several))
}

/// Two bodies of one operation as one, its history that of each.
fn together(a: BRep, b: BRep) -> Result<BRep, BoolError> {
    let (first, second) = (a.step(), b.step());
    let mut both = popkern_bool::concatenate_solids(a, b)?;
    both.follow_history(&first);
    both.follow_history(&second);
    Ok(both)
}

fn failed(label: &str, error: &BoolError) -> ReplayError {
    failed_with(label, FeatureFailure::boolean(label, error).into())
}

fn failed_with(label: &str, error: Box<FeatureFailure>) -> ReplayError {
    ReplayError::FeatureFailed {
        label: label.into(),
        error,
    }
}
