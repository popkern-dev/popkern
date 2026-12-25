//! Which fragments a boolean keeps, and how much of the operands that is
//! decided on: the extent and selection ladders
//! (docs/architecture/fallback-ladders.md §4.1).
//!
//! An extent builds one arrangement (the operands' graph cut along the
//! intersection, walked into fragments); each selection rung decides
//! that arrangement's fragments and assembles the ones it keeps, so a
//! rung never repeats another's work.

use std::borrow::Cow;

use popkern_core::attempt::Climb;
use popkern_core::topology::BRep;

use super::Stage5;
use crate::cellular::boolean::Arrangement;
use crate::complex::serve::SelectionRung;
use crate::decision::BoolDecision;
use crate::error::{BoolDiagnostics, BoolError};
use crate::scope::OperandScopes;
use crate::serve_region::Carried;

popkern_core::ladder! {
    /// How much of the operands a boolean's fragments are selected on.
    /// Each extent answers alike where it applies: a smaller one is
    /// quicker, and one whose carried part does not fit the rest
    /// declines.
    pub(crate) enum ExtentRung: "boolean extent", equal {
        /// The faces near the other body, without their far holes.
        HoleScope => "near faces, far holes carried",
        /// The faces near the other body.
        FaceScope => "near faces",
        /// The whole bodies.
        Whole => "whole bodies",
    }
}

/// What the selection served.
pub(super) enum Selected {
    /// An assembled body, valid and complete in its pcurves, with what
    /// it carries of the operands.
    Merged(Box<(BRep, Carried)>),
    /// The pieces of a non-manifold result, already accepted.
    Split(Box<BRep>),
}

impl Stage5<'_, '_> {
    /// The selection of the smallest extent that serves.
    pub(super) fn select(&mut self) -> Result<Selected, BoolError> {
        let scopes = crate::scope::serving_scopes(self.a, self.b, self.ix, self.op, self.tolerance);
        let mut climb = Climb::new(&ExtentRung::ALL);
        while let Some(extent) = climb.next_rung() {
            let scope = match extent {
                ExtentRung::HoleScope if scopes.sets_holes_aside() => Some(Cow::Borrowed(&scopes)),
                ExtentRung::HoleScope => {
                    climb.skipped("no hole lies apart");
                    continue;
                }
                ExtentRung::FaceScope if scopes.is_whole() => {
                    climb.skipped("every face is near");
                    continue;
                }
                ExtentRung::FaceScope => Some(
                    scopes
                        .faces_only()
                        .map_or(Cow::Borrowed(&scopes), Cow::Owned),
                ),
                ExtentRung::Whole => None,
            };
            match (extent, self.select_within(scope.as_deref())) {
                (_, Ok(selected)) => {
                    climb.served();
                    return Ok(selected);
                }
                (ExtentRung::Whole, whole) => return climb.settle(whole),
                (_, Err(cancelled @ BoolError::Cancelled)) => {
                    return climb.settle(Err(cancelled));
                }
                (ExtentRung::HoleScope | ExtentRung::FaceScope, Err(e)) => climb.declined(e),
            }
        }
        Err(climb.exhausted().into())
    }

    /// The selection over one extent: `scope`, or the whole bodies.
    fn select_within(&mut self, scope: Option<&OperandScopes>) -> Result<Selected, BoolError> {
        let arrangement =
            Arrangement::build(self.a, self.b, self.ix, self.op, self.tolerance, scope)
                .map_err(BoolDiagnostics::into_error)?;
        // Only the whole result is split: a scope's pieces would leave out
        // what it carries.
        let splits = scope.is_none() && self.policy.serves();
        let order = SelectionRung::order();
        let complex_first = order[0] == SelectionRung::Complex;
        let mut verdict: Option<BoolError> = None;
        let mut declined: Option<BoolError> = None;
        let mut climb = Climb::new(order);
        while let Some(rung) = climb.next_rung() {
            match rung {
                SelectionRung::Complex => match arrangement.select(rung) {
                    Ok(selection) => {
                        // The complex decided every fragment: a body that
                        // does not stand is the answer.
                        return match self.accept(arrangement.assemble(&selection)) {
                            Ok((body, carried)) => {
                                climb.served();
                                Ok(Selected::Merged(Box::new((body, carried))))
                            }
                            Err(e) => climb.settle(Err(declined.unwrap_or(e))),
                        };
                    }
                    Err(diag) => match diag.into_error() {
                        // About the result, not the way it was found: final,
                        // or under a serving policy the split's to answer.
                        nm @ BoolError::NonManifoldResult { .. } if splits => {
                            climb.skipped("the result is non-manifold");
                            verdict = Some(nm);
                        }
                        nm @ BoolError::NonManifoldResult { .. } => {
                            return climb.settle(Err(nm));
                        }
                        // About the cut, not the way its pieces are read.
                        broken @ BoolError::HalfCutCurves { .. } => {
                            return climb.settle(Err(broken));
                        }
                        e if complex_first => {
                            climb.fell_back(BoolDecision::PrimaryFallback {
                                operation: self.op,
                                declined: Some(e.clone()),
                            });
                            declined = Some(e);
                        }
                        e => {
                            climb.declined(e.clone());
                            declined.get_or_insert(e);
                        }
                    },
                },
                SelectionRung::ComplexSplit => {
                    let Some(nm) = verdict.take() else {
                        climb.skipped("no non-manifold verdict");
                        continue;
                    };
                    let split = arrangement
                        .select(rung)
                        .and_then(|s| arrangement.assemble(&s));
                    return match self
                        .accept(split)
                        .and_then(|(body, carried)| self.serve_split(body, &carried, &nm))
                    {
                        Ok(body) => {
                            climb.served();
                            Ok(Selected::Split(Box::new(body)))
                        }
                        // The verdict stands: it says where the result
                        // touches itself.
                        Err(e) => {
                            climb.declined(e);
                            Err(nm)
                        }
                    };
                }
                SelectionRung::Cellular => {
                    let merged = arrangement
                        .select(rung)
                        .and_then(|s| arrangement.assemble(&s));
                    match self.accept(merged) {
                        Ok((body, carried)) => {
                            climb.served();
                            return Ok(Selected::Merged(Box::new((body, carried))));
                        }
                        Err(e) if complex_first => return climb.settle(Err(e)),
                        Err(e) => {
                            climb.declined(e.clone());
                            declined = Some(e);
                        }
                    }
                }
            }
        }
        Err(declined.unwrap_or_else(|| climb.exhausted().into()))
    }

    /// An assembled body as it may serve ([`super::complete`]).
    fn accept(
        &self,
        merged: Result<(BRep, Carried), BoolDiagnostics>,
    ) -> Result<(BRep, Carried), BoolError> {
        let (body, carried) = merged.map_err(BoolDiagnostics::into_error)?;
        if let Some(why) = crate::scope::compare_violation(
            (self.a, self.b),
            self.ix,
            self.op,
            self.tolerance,
            &body,
        ) {
            return Err(BoolError::MergeFailed {
                stage: "ScopeCompare".to_string(),
                reason: format!("local scope premise violated: {why}"),
            });
        }
        super::complete(body).map(|body| (body, carried))
    }

    /// Serve the complex's split of the non-manifold verdict `nm`: as it
    /// is when it touches itself nowhere, else as pieces, once every
    /// contact is recorded and `validate_all` accepts them.
    ///
    /// Its contacts are construction's, read from the topology with the
    /// touches marked (W3e), the verdict's among them: the merge may have
    /// taken away the imprint that held one (an edge lying on a face, its
    /// split of the face merged back), and the pieces still meet there.
    fn serve_split(
        &mut self,
        body: BRep,
        carried: &Carried,
        nm: &BoolError,
    ) -> Result<BRep, BoolError> {
        let body = self.serve(body, carried)?;
        let verdict = match nm {
            BoolError::NonManifoldResult { contacts } => contacts.clone(),
            _ => Vec::new(),
        };
        let mut marking = self.touches.clone();
        marking.points.extend(verdict.iter().map(|c| c.location));
        let touches_itself = || {
            // An identity defect is no clean serve either.
            super::super::sense_rescue::marked_with(&body, &marking).map_or(true, |marked| {
                crate::postprocess::zero_thickness::zero_thickness_contacts(&marked, self.tolerance)
                    .map_or(true, |c| !c.is_empty())
            })
        };
        if body.validate_all().is_empty() && !touches_itself() {
            return Ok(body);
        }
        self.touches.contacts = verdict;
        crate::postprocess::split_pieces::accept_split(
            body,
            &self.touches.contacts,
            self.tolerance,
            self.policy,
        )
    }
}
