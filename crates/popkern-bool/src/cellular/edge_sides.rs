//! The two sides of every edge a boolean builds, each given out once.
//!
//! An edge of a solid lies between two faces. The edge is made with its two
//! sides, the faces that need them take them, and at the end none may be
//! left: a side nobody took is a face the selection lost, and a side two
//! faces want is a place where it kept one too many. Either way the result
//! would not close, and the boolean says so here, naming the place.

use popkern_core::constructors::builder::BRepBuilder;
use popkern_core::error::CoreError;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::topology::{BRep, HalfEdgeHandle};
use popkern_math::hash::{FastHashMap, FastHashSet};

use crate::error::{BoolError, SideFault};

/// The sides of the edges built so far.
#[derive(Default)]
pub(super) struct EdgeSides {
    /// By the key of the graph edge each was built for: the side running
    /// that key's way, and the other.
    built: FastHashMap<usize, (HalfEdgeHandle, HalfEdgeHandle)>,
    taken: FastHashSet<HalfEdgeHandle>,
}

impl EdgeSides {
    /// The edge of `key` was built with these two sides.
    pub(super) fn add(&mut self, key: usize, sides: (HalfEdgeHandle, HalfEdgeHandle)) {
        self.built.insert(key, sides);
    }

    /// The side of `key`'s edge running its way (`along`) or the other.
    pub(super) fn of(&self, key: usize, along: bool) -> Option<HalfEdgeHandle> {
        let &(forward, back) = self.built.get(&key)?;
        Some(if along { forward } else { back })
    }

    /// Give `side` to a loop.
    ///
    /// # Errors
    ///
    /// [`BoolError::UnmatchedSide`] when another loop has it.
    pub(super) fn take(&mut self, body: &BRep, side: HalfEdgeHandle) -> Result<(), BoolError> {
        if self.taken.insert(side) {
            return Ok(());
        }
        Err(BoolError::UnmatchedSide {
            fault: SideFault::TakenTwice,
            at: middle(body, side),
        })
    }
}

/// Settle the built edges once every loop is in place: an edge no loop
/// needed goes, with the vertices that leaves alone. With `open` the result
/// is a sheet, and a side nobody took is its boundary.
///
/// # Errors
///
/// [`BoolError::UnmatchedSide`] where one side of an edge was taken and the
/// other was not, in a result that must close.
pub(super) fn settle(builder: &mut BRepBuilder, open: bool) -> Result<(), BoolError> {
    let body = builder.brep_mut();
    let free = |body: &BRep, h: HalfEdgeHandle| {
        let loop_ = body.half_edges.get(h).map(|d| d.loop_);
        loop_.is_none_or(|l| !body.loops.contains_key(l))
    };
    let left: Vec<HalfEdgeHandle> = body.half_edges.keys().filter(|&h| free(body, h)).collect();
    for side in left {
        let Some((edge, mate)) = body.half_edges.get(side).map(|d| (d.edge, d.mate())) else {
            continue;
        };
        let changed = match mate {
            Some(m) if !free(body, m) && !open => {
                return Err(BoolError::UnmatchedSide {
                    fault: SideFault::LeftOver,
                    at: middle(body, side),
                });
            }
            Some(m) if !free(body, m) => body.open_edge_side(side),
            _ => body.drop_loose_edge(edge),
        };
        changed.map_err(CoreError::from)?;
    }
    body.drop_loose_vertices();
    Ok(())
}

/// A point halfway along the edge of `side`.
fn middle(body: &BRep, side: HalfEdgeHandle) -> Point3 {
    let Some(half) = body.half_edges.get(side) else {
        return Point3::new(0.0, 0.0, 0.0);
    };
    if let Some(c) = body.edges.get(half.edge).and_then(|e| e.curve.as_ref()) {
        return c.geometry.point_at(0.5 * (c.t_start + c.t_end));
    }
    let end = |h: Option<HalfEdgeHandle>| {
        h.and_then(|h| body.half_edges.get(h))
            .and_then(|d| body.vertices.get(d.origin))
            .map(|v| v.position)
    };
    match (end(Some(side)), end(half.mate())) {
        (Some(a), Some(b)) => a + (b - a) * 0.5,
        (Some(p), None) | (None, Some(p)) => p,
        (None, None) => Point3::new(0.0, 0.0, 0.0),
    }
}

#[cfg(test)]
#[path = "edge_sides_tests.rs"]
mod tests;
