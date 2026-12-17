//! Shared contracts for transactional Euler operators.

use crate::error::{CoreError, PostconditionDefect, TopologyOperation};
use crate::topology::{BRep, HalfEdgeHandle, LoopHandle};

/// Snapshot of topology arena sizes used for Euler delta checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct EulerTopologyCounts {
    pub(crate) vertices: usize,
    pub(crate) edges: usize,
    pub(crate) half_edges: usize,
    pub(crate) loops: usize,
    pub(crate) faces: usize,
    pub(crate) shells: usize,
    pub(crate) solids: usize,
    pub(crate) boundary_edges: usize,
}

/// Signed topology count delta expected from an Euler operator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EulerDelta {
    /// Vertices.
    pub vertices: isize,
    /// Edges.
    pub edges: isize,
    /// Half-edges.
    pub half_edges: isize,
    /// Loops.
    pub loops: isize,
    /// Faces.
    pub faces: isize,
    /// Shells.
    pub shells: isize,
    /// Solid regions.
    pub solids: isize,
    /// Boundary (free) edges.
    pub boundary_edges: isize,
}

impl EulerTopologyCounts {
    pub(crate) fn from_brep(brep: &BRep) -> Self {
        Self {
            vertices: brep.vertices.len(),
            edges: brep.edges.len(),
            half_edges: brep.half_edges.len(),
            loops: brep.loops.len(),
            faces: brep.faces.len(),
            shells: brep.back_shell_count(),
            solids: brep.solid_regions().len(),
            boundary_edges: brep.free_edges().len(),
        }
    }

    pub(crate) fn delta_to(self, after: Self) -> EulerDelta {
        EulerDelta {
            vertices: count_delta(self.vertices, after.vertices),
            edges: count_delta(self.edges, after.edges),
            half_edges: count_delta(self.half_edges, after.half_edges),
            loops: count_delta(self.loops, after.loops),
            faces: count_delta(self.faces, after.faces),
            shells: count_delta(self.shells, after.shells),
            solids: count_delta(self.solids, after.solids),
            boundary_edges: count_delta(self.boundary_edges, after.boundary_edges),
        }
    }
}

impl EulerDelta {
    pub(crate) const fn mvfs() -> Self {
        Self {
            vertices: 1,
            edges: 0,
            half_edges: 0,
            loops: 1,
            faces: 1,
            shells: 1,
            solids: 1,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn kvfs() -> Self {
        Self {
            vertices: -1,
            edges: 0,
            half_edges: 0,
            loops: -1,
            faces: -1,
            shells: -1,
            solids: -1,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn mev() -> Self {
        Self {
            vertices: 1,
            edges: 1,
            half_edges: 2,
            loops: 0,
            faces: 0,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn kev() -> Self {
        Self {
            vertices: -1,
            edges: -1,
            half_edges: -2,
            loops: 0,
            faces: 0,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn mef() -> Self {
        Self {
            vertices: 0,
            edges: 1,
            half_edges: 2,
            loops: 1,
            faces: 1,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn kef() -> Self {
        Self {
            vertices: 0,
            edges: -1,
            half_edges: -2,
            loops: -1,
            faces: -1,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn kemr() -> Self {
        Self {
            vertices: 0,
            edges: -1,
            half_edges: -2,
            loops: 1,
            faces: 0,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn mekr() -> Self {
        Self {
            vertices: 0,
            edges: 1,
            half_edges: 2,
            loops: -1,
            faces: 0,
            shells: 0,
            solids: 0,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn kfmrh() -> Self {
        Self {
            vertices: 0,
            edges: 0,
            half_edges: 0,
            loops: 0,
            faces: -1,
            shells: -1,
            solids: -1,
            boundary_edges: 0,
        }
    }

    pub(crate) const fn mfkrh() -> Self {
        Self {
            vertices: 0,
            edges: 0,
            half_edges: 0,
            loops: 0,
            faces: 1,
            shells: 1,
            solids: 1,
            boundary_edges: 0,
        }
    }

    /// This delta applied `times` times.
    pub(crate) const fn times(self, times: isize) -> Self {
        Self {
            vertices: self.vertices * times,
            edges: self.edges * times,
            half_edges: self.half_edges * times,
            loops: self.loops * times,
            faces: self.faces * times,
            shells: self.shells * times,
            solids: self.solids * times,
            boundary_edges: self.boundary_edges * times,
        }
    }

    /// This delta followed by `other`.
    pub(crate) const fn then(self, other: Self) -> Self {
        Self {
            vertices: self.vertices + other.vertices,
            edges: self.edges + other.edges,
            half_edges: self.half_edges + other.half_edges,
            loops: self.loops + other.loops,
            faces: self.faces + other.faces,
            shells: self.shells + other.shells,
            solids: self.solids + other.solids,
            boundary_edges: self.boundary_edges + other.boundary_edges,
        }
    }

    pub(crate) fn verify(
        op: TopologyOperation,
        before: EulerTopologyCounts,
        after: EulerTopologyCounts,
        expected: Self,
    ) -> Result<(), CoreError> {
        let actual = before.delta_to(after);
        if actual != expected {
            return Err(CoreError::Postcondition {
                operation: op,
                defects: vec![PostconditionDefect::CountDelta { expected, actual }],
            });
        }
        Ok(())
    }
}

/// The link defects in a neighbourhood, by identity (every handle in
/// them), to tell the defects an operator introduced from those already
/// there.
pub(crate) fn link_defects(
    brep: &BRep,
    half_edges: &[HalfEdgeHandle],
    vertices: &[crate::topology::VertexHandle],
) -> Vec<String> {
    brep.local_link_defects(half_edges, vertices)
        .iter()
        .map(defect_key)
        .collect()
}

/// A link defect's identity: the link itself, not the loop that holds
/// it now or the handle of a successor that starts where the old one did.
/// An operator that moves a half-edge into a new loop (`mef`), or splices
/// a new successor in at the same vertex, has not made a defect the
/// half-edge already had.
fn defect_key(d: &crate::error::ValidationError) -> String {
    use crate::error::ValidationError as V;
    match d {
        // The two vertices that do not meet: an operator may rewire the
        // successor to a new half-edge starting where the old one did.
        V::LoopJunctionMismatch {
            half_edge,
            end,
            next_origin,
            ..
        } => format!("junction {half_edge:?} {end:?} {next_origin:?}"),
        V::BrokenCycle { half_edge, .. } => format!("cycle {half_edge:?}"),
        other => format!("{other:?}"),
    }
}

/// The operator's postcondition: it introduced no link defect in its
/// neighbourhood (the loops of `half_edges`, arguments and results, their
/// edges' fins, and `vertices`; `BRep::local_link_defects`). `before`
/// holds the defects already there (read with the arguments, before the
/// change): operators run mid-surgery, and a defect the surrounding
/// construction leaves is not this operator's. Off only for the negative
/// control (`Mechanism::TopologyPostconditions`).
pub(crate) fn verify_links(
    brep: &BRep,
    op: TopologyOperation,
    before: &[String],
    half_edges: &[HalfEdgeHandle],
    vertices: &[crate::topology::VertexHandle],
) -> Result<(), CoreError> {
    if !crate::mechanism::enabled(crate::mechanism::Mechanism::TopologyPostconditions) {
        return Ok(());
    }
    let introduced: Vec<_> = brep
        .local_link_defects(half_edges, vertices)
        .into_iter()
        .filter(|d| !before.contains(&defect_key(d)))
        .collect();
    if introduced.is_empty() {
        return Ok(());
    }
    Err(CoreError::Postcondition {
        operation: op,
        defects: introduced
            .into_iter()
            .map(PostconditionDefect::Link)
            .collect(),
    })
}

/// The first half-edge of each live loop in `loops` (a seed of its
/// neighbourhood; an empty loop has none).
pub(crate) fn loop_seeds(brep: &BRep, loops: &[LoopHandle]) -> Vec<HalfEdgeHandle> {
    loops
        .iter()
        .filter_map(|l| brep.loops.get(*l).map(|d| d.half_edge))
        .filter(|h| brep.half_edges.contains_key(*h))
        .collect()
}

/// Every loop of `face` (outer and holes), if it is live.
pub(crate) fn face_loops(brep: &BRep, face: crate::topology::FaceHandle) -> Vec<LoopHandle> {
    brep.faces
        .get(face)
        .map(|f| {
            std::iter::once(f.outer_loop)
                .chain(f.inner_loops.iter().copied())
                .collect()
        })
        .unwrap_or_default()
}

/// The half-edges leaving `vertex`, walked round its fan from its
/// outgoing half-edge (the twin of each one's predecessor) and bounded:
/// a broken fan stops the walk, and the vertex check reports it.
pub(crate) fn fan_seeds(brep: &BRep, vertex: crate::topology::VertexHandle) -> Vec<HalfEdgeHandle> {
    let Some(start) = brep.vertices.get(vertex).map(|v| v.outgoing) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut cursor = start;
    for _ in 0..=brep.half_edges.len().min(4096) {
        let Some(he) = brep.half_edges.get(cursor) else {
            break;
        };
        out.push(cursor);
        let Some(next) = brep.half_edges.get(he.prev).and_then(|p| p.mate()) else {
            break;
        };
        if next == start {
            break;
        }
        cursor = next;
    }
    out
}

/// Whether in-place operators check their links: builds with debug
/// assertions or the `topology-checks` feature.
pub(crate) const CHECKING: bool = cfg!(any(debug_assertions, feature = "topology-checks"));

/// [`verify_links`] for an operator that changes the body in place: in
/// builds with debug assertions or the `topology-checks` feature, a
/// broken link is a kernel defect found where it was made, and panics
/// naming the operator (a release build without the feature checks
/// nothing, so it never behaves differently).
#[track_caller]
pub(crate) fn assert_links(
    brep: &BRep,
    op: TopologyOperation,
    before: &[String],
    half_edges: &[HalfEdgeHandle],
    vertices: &[crate::topology::VertexHandle],
) {
    if CHECKING && let Err(e) = verify_links(brep, op, before, half_edges, vertices) {
        panic!("{e}");
    }
}

fn count_delta(before: usize, after: usize) -> isize {
    after as isize - before as isize
}

pub(crate) fn verify_loop_contains_half_edges(
    brep: &BRep,
    loop_: LoopHandle,
    required: &[HalfEdgeHandle],
) -> Result<(), CoreError> {
    let loop_data = brep
        .loops
        .get(loop_)
        .ok_or_else(|| CoreError::PreconditionFailed("loop is not live".into()))?;
    let start = loop_data.half_edge;
    let mut cursor = start;
    let mut visited = std::collections::BTreeSet::new();
    for _ in 0..=brep.half_edges.len() {
        let half_edge = brep.half_edges.get(cursor).ok_or_else(|| {
            CoreError::PreconditionFailed("loop references a missing half-edge".into())
        })?;
        if half_edge.loop_ != loop_ {
            return Err(CoreError::PreconditionFailed(
                "loop walk left the expected loop".into(),
            ));
        }
        if !visited.insert(cursor) {
            return Err(CoreError::PreconditionFailed(
                "loop repeats before closing".into(),
            ));
        }
        cursor = half_edge.next;
        if cursor == start {
            if required.iter().all(|half_edge| visited.contains(half_edge)) {
                return Ok(());
            }
            return Err(CoreError::PreconditionFailed(
                "loop is missing required half-edge".into(),
            ));
        }
    }
    Err(CoreError::PreconditionFailed(
        "loop did not close during verification".into(),
    ))
}

/// A fault switch for the postcondition check's negative control
/// (`cfg(test)` only, never public API):
/// while on, `mef` wires the ring of the edge it cuts beside wrongly, a
/// link its own checks do not read.
#[cfg(test)]
pub mod fault {
    use std::cell::Cell;

    thread_local! {
        static MEF_MISWIRE: Cell<bool> = const { Cell::new(false) };
    }

    /// Run `f` with `mef` miswiring a neighbour's ring.
    pub fn with_mef_miswire<R>(f: impl FnOnce() -> R) -> R {
        struct Off;
        impl Drop for Off {
            fn drop(&mut self) {
                MEF_MISWIRE.with(|c| c.set(false));
            }
        }
        MEF_MISWIRE.with(|c| c.set(true));
        let _off = Off;
        f()
    }

    pub(crate) fn mef_miswire() -> bool {
        MEF_MISWIRE.with(Cell::get)
    }
}
