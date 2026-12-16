//! What each check could not measure.
//!
//! Most checks pass an entity that lacks the geometry they read: a face
//! with no surface, an edge with no curve, a fin with no pcurve. Each
//! check declares the geometry it reads ([`needs`]), and the entities
//! lacking it are its unmeasured list. Checks that can also fail to
//! decide on present geometry (an undecided winding, a hole wrapping a
//! period, a volume that cannot be summed, pairs past a budget) report
//! those themselves through their findings forms (`table.rs`).
//!
//! The audit behind this table (2026-12-16, every skip point of every
//! check) is in the design's implementation log: skips on broken
//! structure (a missing loop, face or twin) are other checks' findings,
//! not unmeasured entities; skips of what a check does not apply to (a
//! non-periodic face for the period winding, a non-arc curve for the
//! curve window, a seam for canonical forward) are not either.

use super::{BodyCheck, EntityRef};
use crate::topology::{BRep, TopologyRole};

/// The geometry a check reads.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Needs {
    /// Edge curves.
    curves: bool,
    /// Face surfaces.
    surfaces: bool,
    /// Fin pcurves (on faces with surfaces; a fin on a face with none is
    /// covered by the face).
    pcurves: bool,
}

/// What `check` reads.
pub(super) fn needs(check: BodyCheck) -> Needs {
    let (curves, surfaces, pcurves) = match check {
        BodyCheck::FaceOrientation | BodyCheck::PcurvePresence | BodyCheck::SelfIntersection => {
            (false, true, false)
        }
        BodyCheck::WindingHonesty | BodyCheck::InnerLoopWinding | BodyCheck::LoopPeriodWinding => {
            (false, true, true)
        }
        BodyCheck::PcurveConsistency => (true, true, true),
        BodyCheck::CurveWindow | BodyCheck::LoopClosure | BodyCheck::Watertight => {
            (true, false, false)
        }
        // Check 9 reports its own: no curve, no surface, no projection.
        BodyCheck::CurveSurface => (false, false, false),
        _ => (false, false, false),
    };
    Needs {
        curves,
        surfaces,
        pcurves,
    }
}

/// The entities lacking what `needs` reads, pushed to `out`.
pub(super) fn missing_geometry(brep: &BRep, needs: Needs, out: &mut Vec<EntityRef>) {
    if needs.curves {
        out.extend(
            brep.edges
                .iter()
                .filter(|(_, e)| e.curve.is_none())
                .map(|(h, _)| EntityRef::Edge(h)),
        );
    }
    if needs.surfaces {
        out.extend(
            brep.faces
                .iter()
                .filter(|(_, f)| f.surface.is_none())
                .map(|(h, _)| EntityRef::Face(h)),
        );
    }
    if needs.pcurves {
        out.extend(
            brep.half_edges
                .iter()
                .filter(|(_, h)| h.pcurve.is_none())
                .filter(|(_, h)| {
                    brep.loops
                        .get(h.loop_)
                        .and_then(|l| brep.faces.get(l.face))
                        .is_some_and(|f| f.surface.is_some())
                })
                .map(|(h, _)| EntityRef::HalfEdge(h)),
        );
    }
}

/// Edges the watertightness check passes by role: retired construction
/// scaffolding, whose curves may be stale, is not measured. A served
/// body should hold none, so each one is reported.
pub(super) fn residual_edges(brep: &BRep, out: &mut Vec<EntityRef>) {
    out.extend(
        brep.edges
            .iter()
            .filter(|(_, e)| e.role == TopologyRole::ConstructionResidual && e.curve.is_some())
            .map(|(h, _)| EntityRef::Edge(h)),
    );
}

/// `list` with repeats removed, first occurrence kept.
pub(super) fn dedup(list: &mut Vec<EntityRef>) {
    let mut seen = popkern_math::hash::FastHashSet::default();
    list.retain(|e| seen.insert(*e));
}
