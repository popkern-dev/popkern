//! Span pairs whose control boxes overlap, found through a box tree over
//! one curve's Bézier spans (split from `nurbs_nurbs.rs`).
//!
//! PK-1302: a partition record fitted through a long march carries tens
//! of thousands of spans, and testing every span of one curve against
//! every span of the other (each box recomputed per pair) held a
//! three-body scene's record-crossing split for minutes. The tree holds
//! the boxes of contiguous runs of spans; a run's box contains its
//! spans' boxes, so a run whose box misses the query box holds no
//! overlapping span, and the pairs reported are exactly those of the
//! pairwise test, in the same order.

use crate::geometry::Point3;

/// An axis-aligned box `(min, max)`.
pub(super) type Aabb = (Point3, Point3);

/// Spans per leaf run.
const LEAF: usize = 4;

/// The box of a control polygon; `None` when it has no points.
pub(super) fn control_box(points: &[Point3]) -> Option<Aabb> {
    let first = points.first()?;
    let (mut lo, mut hi) = (*first, *first);
    for p in points {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    Some((lo, hi))
}

/// Whether two closed boxes share a point.
pub(super) fn boxes_overlap(a: &Aabb, b: &Aabb) -> bool {
    a.0.x <= b.1.x
        && a.1.x >= b.0.x
        && a.0.y <= b.1.y
        && a.1.y >= b.0.y
        && a.0.z <= b.1.z
        && a.1.z >= b.0.z
}

fn union(a: &Aabb, b: &Aabb) -> Aabb {
    (
        Point3::new(a.0.x.min(b.0.x), a.0.y.min(b.0.y), a.0.z.min(b.0.z)),
        Point3::new(a.1.x.max(b.1.x), a.1.y.max(b.1.y), a.1.z.max(b.1.z)),
    )
}

/// A node: the box of spans `lo..hi`, and its two halves unless a leaf.
struct Node {
    bounds: Aabb,
    lo: usize,
    hi: usize,
    halves: Option<(usize, usize)>,
}

/// A box tree over a curve's spans in curve order; a span with no
/// control points has no box and meets nothing.
pub(super) struct SpanTree {
    spans: Vec<Option<Aabb>>,
    nodes: Vec<Node>,
    root: Option<usize>,
}

impl SpanTree {
    /// The tree over `spans`, each span's box or `None`.
    pub(super) fn new(spans: Vec<Option<Aabb>>) -> Self {
        let mut tree = Self {
            spans,
            nodes: Vec::new(),
            root: None,
        };
        tree.root = tree.build(0, tree.spans.len());
        tree
    }

    fn build(&mut self, lo: usize, hi: usize) -> Option<usize> {
        if lo >= hi {
            return None;
        }
        let (bounds, halves) = if hi - lo <= LEAF {
            let mut boxes = self.spans[lo..hi].iter().flatten();
            let first = *boxes.next()?;
            (boxes.fold(first, |acc, b| union(&acc, b)), None)
        } else {
            let mid = lo + (hi - lo) / 2;
            match (self.build(lo, mid), self.build(mid, hi)) {
                (Some(l), Some(r)) => (
                    union(&self.nodes[l].bounds, &self.nodes[r].bounds),
                    Some((l, r)),
                ),
                (Some(only), None) | (None, Some(only)) => return Some(only),
                (None, None) => return None,
            }
        };
        self.nodes.push(Node {
            bounds,
            lo,
            hi,
            halves,
        });
        Some(self.nodes.len() - 1)
    }

    /// Calls `visit` with each span whose box overlaps `query`, in
    /// increasing order.
    pub(super) fn for_each_overlap(&self, query: &Aabb, mut visit: impl FnMut(usize)) {
        let mut stack: Vec<usize> = self.root.into_iter().collect();
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n];
            if !boxes_overlap(&node.bounds, query) {
                continue;
            }
            match node.halves {
                // The right half first onto the stack: the left is
                // visited first, so spans come out in curve order.
                Some((l, r)) => {
                    stack.push(r);
                    stack.push(l);
                }
                None => {
                    for k in node.lo..node.hi {
                        if self.spans[k].is_some_and(|b| boxes_overlap(&b, query)) {
                            visit(k);
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
#[path = "nurbs_nurbs_span_tree_tests.rs"]
mod tests;
