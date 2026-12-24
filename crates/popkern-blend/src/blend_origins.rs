//! Where a blend's faces come from (docs/architecture/entity-history.md):
//! a strip from the edge it rounds or bevels, a corner's faces from the
//! vertex. Trims of the supports are pieces of them, said by the operators
//! that cut them.

use popkern_core::topology::entity_history::{Origin, Source};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};
use popkern_math::hash::FastHashMap;

use crate::construct::EdgeGeometry;

/// Each blended edge's strip and what it is made from.
pub(crate) struct Strips(Vec<(FaceHandle, Origin)>);

impl Strips {
    /// The strips `faces` built on `input`, by the index of their edge.
    pub(crate) fn of(
        input: &BRep,
        edges: &[EdgeGeometry],
        faces: &FastHashMap<usize, FaceHandle>,
    ) -> Self {
        let mut strips: Vec<(usize, FaceHandle)> = faces.iter().map(|(&i, &f)| (i, f)).collect();
        strips.sort_unstable_by_key(|(i, _)| *i);
        Self(
            strips
                .into_iter()
                .map(|(i, face)| {
                    let cause = input.sources_of([edges[i].analysis.edge.into()]);
                    (face, Origin::From(cause))
                })
                .collect(),
        )
    }

    /// Say so on `body` of the strips it still has.
    pub(crate) fn state(&self, body: &mut BRep) {
        for (face, origin) in &self.0 {
            body.set_origin(*face, origin.clone());
        }
    }
}

/// What the faces closing the corner at `vertex` of `input` are made
/// from: the vertex, or the corner's edges where the vertex is one an
/// earlier stage put there.
pub(crate) fn corner_cause(
    input: &BRep,
    vertex: VertexHandle,
    edges: impl Iterator<Item = EdgeHandle>,
) -> Vec<Source> {
    let at_vertex = input.sources_of([vertex.into()]);
    if at_vertex.is_empty() {
        input.sources_of(edges.map(Into::into))
    } else {
        at_vertex
    }
}
