//! Imprint operation: project intersection curves of one body onto another,
//! splitting its faces at the intersection, without removing any material.
//!
//! The result is the target body with additional edges where the tool body
//! intersects it. Essential for downstream meshing, feature recognition,
//! and staged boolean workflows.
//!
//! Two distances of its own ([`ImprintOptions`]), because they are two
//! questions: how near a face of the tool must come to be drawn, and how
//! small an outline is too small to draw.

use popkern_core::attempt::Climb;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind, FaceHandle};

use super::imprint_outlines::large_enough;
use super::meeting_curves::meetings;
use crate::coincidence::fit::{Joined, close_gaps};
use crate::decision::BoolDecision;
use crate::error::{BoolError, InputFault, ResultFault};
use crate::options::Fit;
use crate::split::{Cut, Split};

pub use super::imprint_classify::FaceClass;

/// How an imprint reads the bodies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ImprintOptions {
    /// How near a face of the tool must lie to one of the target's to be on
    /// it: a tool made or imported a little off its target still draws its
    /// outline there.
    pub reach: Fit,
    /// An outline shorter than this many metres all told is left out, and
    /// said so ([`crate::sub_tolerance::SubToleranceKind::OutlineNotDrawn`]).
    /// A short piece of a longer outline stays: without it the outline would
    /// not close.
    pub shortest: f64,
}

impl Default for ImprintOptions {
    fn default() -> Self {
        Self {
            reach: Fit::Resolution,
            shortest: Tolerance::default().linear(),
        }
    }
}

/// Result of an imprint operation.
#[derive(Debug)]
pub struct ImprintResult {
    /// The target body with intersection curves split into its faces.
    /// Faces that crossed an intersection curve have been replaced by
    /// fragments along the curve; faces that did not cross any curve
    /// are unchanged. The tool body is consumed and not returned.
    pub imprinted_target: BRep,
    /// The intersection curves that drove the imprint, for inspection
    /// or to drive secondary operations.
    pub curves: Vec<ImprintCurve>,
    /// Number of face pairs tested.
    pub pairs_tested: usize,
    /// Where each face of `imprinted_target` lies relative to the tool.
    pub classes: Vec<(FaceHandle, FaceClass)>,
}

/// The bodies the operation returns keep their check reports
/// (`popkern_core::kept_report!`, FD2 S3).
impl popkern_core::validation::report::CarriesBodies for ImprintResult {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut popkern_core::topology::BRep)) {
        visit(&mut self.imprinted_target);
    }
}

impl ImprintResult {
    /// The class of `face` of the imprinted target; `None` for a face
    /// that is not its own.
    pub fn class_of(&self, face: FaceHandle) -> Option<FaceClass> {
        self.classes
            .iter()
            .find(|(f, _)| *f == face)
            .map(|(_, c)| *c)
    }

    /// The imprinted target's faces of `class`.
    pub fn faces_classified(&self, class: FaceClass) -> impl Iterator<Item = FaceHandle> + '_ {
        self.classes
            .iter()
            .filter(move |(_, c)| *c == class)
            .map(|(f, _)| *f)
    }
}

/// A curve produced by the imprint operation.
#[derive(Debug, Clone)]
pub struct ImprintCurve {
    /// The intersection curve.
    pub curve: CurveOnSurface,
    /// Face on the target body that this curve lies on.
    pub target_face: FaceHandle,
    /// Face on the tool body that produced this curve.
    pub tool_face: FaceHandle,
}

/// Compute the imprint of a tool body onto a target body.
///
/// Finds all intersection curves between `target` and `tool`, then splits
/// the target's faces along them. The tool body is consumed and not
/// returned; the original `target` is unchanged (the result is built from a
/// clone).
///
/// # Errors
///
/// As [`imprint_with_options`].
pub fn imprint(target: &BRep, tool: &BRep) -> Result<ImprintResult, BoolError> {
    popkern_core::kept_report!({ imprinting(target, tool, &ImprintOptions::default()) })
}

/// [`imprint`] with its own reach and smallest outline.
///
/// # Errors
///
/// [`BoolError::UnsupportedBodyKind`] for a body with no faces of its own to
/// draw on or with; [`BoolError::IntersectionFailed`] or
/// [`BoolError::CurveNotCut`] naming the two faces whose curve could not be
/// found, never an imprint with a line missing; [`BoolError::FitTooLarge`]
/// for a reach that would swallow an edge or wall beside the faces it joins;
/// [`BoolError::DegenerateInput`] for a distance that is none.
pub fn imprint_with_options(
    target: &BRep,
    tool: &BRep,
    options: &ImprintOptions,
) -> Result<ImprintResult, BoolError> {
    popkern_core::kept_report!({ imprinting(target, tool, options) })
}

fn imprinting(
    target: &BRep,
    tool: &BRep,
    options: &ImprintOptions,
) -> Result<ImprintResult, BoolError> {
    if !(options.shortest.is_finite() && options.shortest >= 0.0) {
        return Err(BoolError::DegenerateInput(InputFault::ShortestOutline(
            options.shortest,
        )));
    }
    let tolerance = &Tolerance::default();
    let ways = ways(target, tool)?;
    let mut joined = Joined::default();
    let tool = &close_gaps(&[target], tool.clone(), options.reach, &mut joined)?;
    let (met, pairs_tested) = meetings(target, tool, tolerance)?;
    let curves: Vec<ImprintCurve> = met
        .into_iter()
        .map(|m| ImprintCurve {
            curve: m.curve,
            target_face: m.faces.0,
            tool_face: m.faces.1,
        })
        .collect();
    let met = curves.len();
    let curves = large_enough(curves, options.shortest);
    let mut imprinted_target = if curves.is_empty() {
        target.clone().as_result()
    } else {
        imprinted(target, tool, &curves, ways, curves.len() < met)?
    };
    joined.stamp(&mut imprinted_target);
    let classes = super::imprint_classify::classify_faces(&imprinted_target, tool, tolerance);
    Ok(ImprintResult {
        imprinted_target,
        curves,
        pairs_tested,
        classes,
    })
}

/// How a target of its kind is drawn on, by a tool of its kind: the ways to
/// try, best first.
fn ways(target: &BRep, tool: &BRep) -> Result<&'static [ImprintRung], BoolError> {
    crate::kind_gate::require_size_box(&[target, tool])?;
    let refused = |kind, operand| BoolError::UnsupportedBodyKind {
        operation: "imprint",
        operand,
        kind,
        accepted: &[BodyKind::Solid, BodyKind::Sheet],
    };
    match (target.body_kind(), tool.body_kind()) {
        // Two solids part space, and the target's faces with it.
        (BodyKind::Solid, BodyKind::Solid) => Ok(&ImprintRung::ALL),
        // A sheet parts no space: only its curves say where it runs.
        (BodyKind::Solid | BodyKind::Sheet, BodyKind::Solid | BodyKind::Sheet) => {
            Ok(&[ImprintRung::AlongCurves])
        }
        // An empty body, points or a wire have no face to draw with, and no
        // face to draw on. A general body has faces that share an edge with
        // more than one other: cutting one would part them all.
        (BodyKind::Solid | BodyKind::Sheet, kind) => Err(refused(kind, 1)),
        (kind, _) => Err(refused(kind, 0)),
    }
}

/// The target's faces split by the tool, by the first of `ways` that can.
/// The cell complex draws every curve, so with some `left_out` it is not
/// asked.
fn imprinted(
    target: &BRep,
    tool: &BRep,
    curves: &[ImprintCurve],
    ways: &'static [ImprintRung],
    left_out: bool,
) -> Result<BRep, BoolError> {
    let mut climb = Climb::new(ways);
    while let Some(rung) = climb.next_rung() {
        match rung {
            ImprintRung::Partition if left_out => climb.skipped("outlines too small to draw"),
            ImprintRung::Partition => {
                match crate::partition::partition(&[target, tool]).and_then(|p| p.imprinted(0)) {
                    Ok(body) => {
                        climb.served();
                        return Ok(body);
                    }
                    Err(cancelled @ BoolError::Cancelled) => {
                        return climb.settle(Err(cancelled));
                    }
                    Err(declined) => climb.fell_back(BoolDecision::ImprintFallback { declined }),
                }
            }
            ImprintRung::AlongCurves => {
                let cuts: Vec<Cut<'_>> = curves
                    .iter()
                    .map(|c| Cut {
                        faces: vec![c.target_face],
                        curve: &c.curve,
                    })
                    .collect();
                let split = Split::along(target.clone().as_result(), &cuts);
                return climb.settle(split.and_then(|s| {
                    (s.body.validate()).map_err(|e| {
                        BoolError::ValidationFailed(ResultFault::Invalid(Box::new(e)))
                    })?;
                    Ok(s.body)
                }));
            }
        }
    }
    Err(climb.exhausted().into())
}

popkern_core::ladder! {
    /// How a target's faces are split by a tool.
    pub(crate) enum ImprintRung: "imprint" {
        /// As the cell complex splits them (two solids).
        Partition => "partition imprint",
        /// Along the records' target-side curves.
        AlongCurves => "split along the intersection curves",
    }
}

#[cfg(test)]
#[path = "imprint_tests.rs"]
mod tests;
