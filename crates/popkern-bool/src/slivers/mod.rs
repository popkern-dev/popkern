//! Slivers: faces and edges too thin to be told from none at all.
//!
//! Each face is measured and sorted into a kind ([`SliverKind`]); each kind
//! has one cure ([`cure`]), made of Euler operators, tried on a copy and
//! dropped if the check after it fails. A narrow face is not a sliver: only
//! one no wider than the resolution is, or less where the parts round it are
//! small themselves ([`measure`]). A sliver whose neighbour is a sliver is
//! left: which of them goes would be a guess.

mod cure;
mod measure;

use popkern_core::geometry::Point3;
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

use crate::decision::BoolDecision;
use crate::serve_region::ServeRegion;

/// What makes a sliver.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SliverKind {
    /// A face whose two long sides lie along each other: the two become one
    /// edge.
    LongEdge,
    /// A sound face's edge no longer than the limit: it becomes a vertex.
    ShortEdge(EdgeHandle),
    /// A band between two loops that lie along each other: the two become
    /// one.
    Ring,
    /// A face under the limit every way: it becomes a vertex.
    Thin,
}

/// A sliver found in a body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sliver {
    /// The face, or a face the short edge bounds.
    pub face: FaceHandle,
    /// What makes it one.
    pub kind: SliverKind,
    /// How wide it is: the farthest any point of one side stands from the
    /// other; of a short edge or a thin face, how far it reaches.
    pub width: f64,
    /// A point of it.
    pub at: Point3,
}

/// Why a sliver was left in the body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SliverLeft {
    /// A neighbour is a sliver too.
    BesideSliver,
    /// It lies beside a face the operation may not change.
    BesideUntouched,
    /// No cure of its kind fits the edges round it.
    NoCure,
    /// The body failed its check after the cure, which was dropped.
    CheckFailed,
}

impl std::fmt::Display for Sliver {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let what = match self.kind {
            SliverKind::LongEdge => "a face between two sides that lie along each other",
            SliverKind::ShortEdge(_) => "an edge",
            SliverKind::Ring => "a band between two loops that lie along each other",
            SliverKind::Thin => "a face",
        };
        write!(f, "{what}, {:.1e} across at {:?}", self.width, self.at)
    }
}

impl std::fmt::Display for SliverLeft {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::BesideSliver => "a neighbour is a sliver too",
            Self::BesideUntouched => "it lies beside a face the operation did not change",
            Self::NoCure => "no cure fits the edges round it",
            Self::CheckFailed => "the body failed its check without it",
        })
    }
}

/// What [`cure_slivers`] did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SliverReport {
    /// The slivers taken out.
    pub cured: Vec<Sliver>,
    /// Those left, and why.
    pub left: Vec<(Sliver, SliverLeft)>,
}

/// The slivers of `brep` at `tolerance`, each face's own and then the short
/// edges of sound faces.
pub fn find_slivers(brep: &BRep, tolerance: &Tolerance) -> Vec<Sliver> {
    find_in(brep, tolerance, &ServeRegion::Whole)
}

fn find_in(brep: &BRep, tolerance: &Tolerance, region: &ServeRegion) -> Vec<Sliver> {
    let faces = brep.faces.keys().filter(|&f| region.admits_face(f));
    let faces: Vec<FaceHandle> = faces.collect();
    let measured = measure::Measured::of(brep, &faces);
    let mut found: Vec<Sliver> = faces
        .iter()
        .filter_map(|&f| measured.sliver_face(f, tolerance))
        .collect();
    let faces: Vec<FaceHandle> = found.iter().map(|s| s.face).collect();
    let short = brep.edges.keys().filter(|&e| region.admits_edge(brep, e));
    found.extend(short.filter_map(|e| measured.short_edge(e, &faces, tolerance)));
    found
}

/// Takes the slivers out of `brep`, each by the cure of its kind; those it
/// can't are left as they are and reported. Every one is recorded
/// ([`BoolDecision::SliverCured`], [`BoolDecision::SliverLeft`]).
pub fn cure_slivers(brep: &mut BRep, tolerance: &Tolerance) -> SliverReport {
    cure_slivers_in(brep, tolerance, &ServeRegion::Whole)
}

/// [`cure_slivers`] for what `region` admits.
pub(crate) fn cure_slivers_in(
    brep: &mut BRep,
    tolerance: &Tolerance,
    region: &ServeRegion,
) -> SliverReport {
    let mut report = SliverReport::default();
    if !enabled(Mechanism::SliverCures) {
        return report;
    }
    let found = find_in(brep, tolerance, region);
    let slivers: Vec<FaceHandle> = found
        .iter()
        .filter(|s| !matches!(s.kind, SliverKind::ShortEdge(_)))
        .map(|s| s.face)
        .collect();
    for sliver in found {
        if !still_there(brep, &sliver) {
            // An earlier cure took it with it: a face's short ends go with
            // the face.
            continue;
        }
        let done = check_neighbours(brep, &sliver, &slivers, region)
            .and_then(|()| cure::cure(brep, &sliver, tolerance));
        match done {
            Ok(cured) => {
                *brep = cured;
                popkern_core::decision::emit(BoolDecision::SliverCured(sliver));
                report.cured.push(sliver);
            }
            Err(why) => {
                popkern_core::decision::emit(BoolDecision::SliverLeft { sliver, why });
                report.left.push((sliver, why));
            }
        }
    }
    report
}

fn still_there(brep: &BRep, sliver: &Sliver) -> bool {
    match sliver.kind {
        SliverKind::ShortEdge(edge) => brep.edges.contains_key(edge),
        SliverKind::LongEdge | SliverKind::Ring | SliverKind::Thin => {
            brep.faces.contains_key(sliver.face)
        }
    }
}

/// The faces a cure reads or changes are all the operation's to change, and
/// none of them is a sliver itself.
fn check_neighbours(
    brep: &BRep,
    sliver: &Sliver,
    slivers: &[FaceHandle],
    region: &ServeRegion,
) -> Result<(), SliverLeft> {
    let round = match sliver.kind {
        SliverKind::ShortEdge(edge) => cure::faces_at_ends(brep, edge),
        SliverKind::LongEdge | SliverKind::Ring | SliverKind::Thin => {
            measure::neighbours(brep, sliver.face)
        }
    };
    if round.iter().any(|f| slivers.contains(f)) {
        return Err(SliverLeft::BesideSliver);
    }
    if round.iter().any(|&f| !region.admits_face(f)) {
        return Err(SliverLeft::BesideUntouched);
    }
    Ok(())
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
