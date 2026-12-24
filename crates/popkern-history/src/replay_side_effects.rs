//! What a feature execution reports back to the replay loop besides
//! its body: consumed bodies and the evidence record.

use popkern_bool::FaceClass;
use popkern_core::topology::{BRep, FaceHandle};

use crate::node::BodyId;
use crate::replay_report::FeatureEvidence;

/// Returned from [`execute_feature`] so that the caller can apply deferred
/// mutations (e.g. removing consumed tool bodies) only on success.
pub(crate) struct ExecuteSideEffects {
    /// Body IDs that were consumed by this feature (e.g. Boolean tool body).
    pub consumed_bodies: Vec<BodyId>,
    /// What the operation reported: warnings, blend evidence, fallback
    /// firings, skip records (the replay report channel).
    pub evidence: FeatureEvidence,
    /// Other bodies this feature rewrote (the source of separated
    /// pieces), stored in place of their BReps on success.
    pub written_bodies: Vec<(BodyId, BRep)>,
    /// The bodies a feature serving several bodies served (a split's
    /// pieces, a split-policy boolean's), in the operation's order: the
    /// replay assigns them to the node's bodies
    /// (`replay_outputs::assign`). Empty for a feature serving its one
    /// body in place.
    pub served_bodies: Vec<BRep>,
    /// Where each face of an imprinted body lies on the tool, by its
    /// handle: reported by its name once the body is named.
    pub imprinted: Vec<(FaceHandle, FaceClass)>,
}

impl ExecuteSideEffects {
    /// No side effects and nothing reported.
    pub fn empty() -> Self {
        Self {
            consumed_bodies: Vec::new(),
            evidence: FeatureEvidence::empty(),
            written_bodies: Vec::new(),
            served_bodies: Vec::new(),
            imprinted: Vec::new(),
        }
    }

    /// No consumed bodies; the operation's evidence.
    pub fn reported(evidence: FeatureEvidence) -> Self {
        Self {
            consumed_bodies: Vec::new(),
            evidence,
            written_bodies: Vec::new(),
            served_bodies: Vec::new(),
            imprinted: Vec::new(),
        }
    }

    /// The bodies the feature left: those it served, or `brep`, the one it
    /// worked on, and any other it rewrote.
    pub fn results<'a>(&'a mut self, brep: &'a mut BRep) -> Vec<&'a mut BRep> {
        let mut results: Vec<&mut BRep> = self.served_bodies.iter_mut().collect();
        if results.is_empty() {
            results.push(brep);
        }
        results.extend(self.written_bodies.iter_mut().map(|(_, body)| body));
        results
    }

    /// Report where each face of an imprinted `brep` lies, by the names it
    /// now has.
    pub fn report_imprint(&mut self, brep: &BRep) {
        if self.imprinted.is_empty() {
            return;
        }
        let classes = std::mem::take(&mut self.imprinted).into_iter();
        let classes = classes
            .filter_map(|(face, class)| {
                let id = brep.faces.get(face)?.name?;
                Some((brep.name_pool.get(id)?.clone(), class))
            })
            .collect();
        self.evidence.imprint = Some(crate::replay_report::ImprintRecord { classes });
    }
}
