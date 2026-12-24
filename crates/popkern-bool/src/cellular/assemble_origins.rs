//! Where each entity of an assembled body came from, stated while it is
//! built from the graph that knows (`popkern_core::topology::
//! entity_history`).
//!
//! A face is a piece of its fragment's face, and of every face of
//! another operand covering the same patch (the same-domain groups the
//! complex uses). An edge is a piece of the operand edges its graph edge
//! copies, splits or stands for, coincident ones included; one on a
//! record alone is new, because of the two faces that cross there. A
//! vertex is a piece of the operand vertices its node holds, else it is
//! only where its edges meet.

use std::collections::BTreeMap;

use popkern_core::constructors::builder::BRepBuilder;
use popkern_core::topology::entity_history::{Origin, Source};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

use crate::merge::graph::{EdgeSource, FaceRef, IntersectionGraph};
use crate::merge::walk::Fragment;

/// What the graph says of the entities built from it.
pub(super) struct GraphOrigins<'a> {
    graph: &'a IntersectionGraph,
    fragments: &'a [Fragment],
    operands: &'a [&'a BRep],
    /// Per fragment, the other operands' faces covering its patch.
    partners: Vec<Vec<FaceRef>>,
    /// Graph edge keys that are one edge, by each of them.
    together: BTreeMap<usize, Vec<usize>>,
}

/// Graph edges found to be one edge, a pair at a time.
#[derive(Default)]
struct SameEdges {
    parent: BTreeMap<usize, usize>,
}

impl SameEdges {
    fn root(&self, mut key: usize) -> usize {
        while let Some(&up) = self.parent.get(&key).filter(|&&up| up != key) {
            key = up;
        }
        key
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        self.parent.entry(a).or_insert(a);
        self.parent.insert(b, a);
    }

    /// Every joined edge's whole group.
    fn groups(&self) -> BTreeMap<usize, Vec<usize>> {
        let mut of_root: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &key in self.parent.keys() {
            of_root.entry(self.root(key)).or_default().push(key);
        }
        let shared = of_root.into_values().filter(|g| g.len() > 1);
        shared
            .flat_map(|g| g.clone().into_iter().map(move |k| (k, g.clone())))
            .collect()
    }
}

impl<'a> GraphOrigins<'a> {
    pub(super) fn new(
        graph: &'a IntersectionGraph,
        fragments: &'a [Fragment],
        operands: &'a [&'a BRep],
    ) -> Self {
        let mut partners = vec![Vec::new(); fragments.len()];
        let mut same = SameEdges::default();
        let key = |h: usize| h.min(graph.half_edges[h].twin);
        for (&removed, &kept) in &graph.duplicate_of {
            same.join(key(kept), key(removed));
        }
        // Only coincident faces have patches and boundaries in common.
        if !graph.coincident_faces.is_empty() {
            use crate::complex::{hole_phantoms, same_domain, spans};
            let reps = spans::unify_spans(operands, graph, fragments, graph.linear);
            let fillers = hole_phantoms::hole_filling_fragments(graph, fragments, operands, &reps);
            let groups =
                same_domain::same_domain_groups(graph, fragments, &reps, &graph.coincident_faces);
            for group in groups {
                let own: Vec<usize> = group.into_iter().filter(|&f| !fillers[f]).collect();
                for &f in &own {
                    let others = own.iter().map(|&g| fragments[g].face);
                    let operand = fragments[f].face.operand;
                    partners[f].extend(others.filter(|o| o.operand != operand));
                }
            }
            for (&k, rep) in &reps {
                same.join(rep.key, k);
            }
        }
        Self {
            graph,
            fragments,
            operands,
            partners,
            together: same.groups(),
        }
    }

    /// `result` was built from fragment `fragment`.
    pub(super) fn face(&self, builder: &mut BRepBuilder, fragment: usize, result: FaceHandle) {
        let mut of = Vec::new();
        for f in std::iter::once(&self.fragments[fragment].face).chain(&self.partners[fragment]) {
            let source = self.operands[f.operand.index()].source(f.face);
            if !of.contains(&source) {
                of.push(source);
            }
        }
        builder.brep_mut().set_origin(result, Origin::Piece(of));
    }

    /// `result` was built from the graph edges `keys` (one, or one and
    /// those found to be the same edge).
    pub(super) fn edge(&self, builder: &mut BRepBuilder, keys: &[usize], result: EdgeHandle) {
        let (mut pieces, mut faces): (Vec<Source>, Vec<Source>) = Default::default();
        let mut add = |into: bool, source: Source| {
            let list = if into { &mut pieces } else { &mut faces };
            if !list.contains(&source) {
                list.push(source);
            }
        };
        for key in keys {
            let same = self.together.get(key).map(Vec::as_slice).unwrap_or(&[]);
            for &k in std::iter::once(key).chain(same) {
                match self.graph.half_edges[k].source {
                    EdgeSource::Original(operand, e)
                    | EdgeSource::Split {
                        operand,
                        original: e,
                    } => add(true, self.operands[operand.index()].source(e)),
                    EdgeSource::Shared {
                        face_a,
                        face_b,
                        operands: [a, b],
                    } => {
                        add(false, self.operands[a.index()].source(face_a));
                        add(false, self.operands[b.index()].source(face_b));
                    }
                }
            }
        }
        let origin = if pieces.is_empty() {
            Origin::From(faces)
        } else {
            Origin::Piece(pieces)
        };
        builder.brep_mut().set_origin(result, origin);
    }

    /// `result` was built at graph node `node`.
    pub(super) fn vertex(&self, builder: &mut BRepBuilder, node: usize, result: VertexHandle) {
        let Some(held) = self.graph.node_vertices.get(&node) else {
            return;
        };
        let of = held
            .iter()
            .map(|&(operand, v)| self.operands[operand.index()].source(v))
            .collect();
        builder.brep_mut().set_origin(result, Origin::Piece(of));
    }
}
