//! Where a blend's faces come from (docs/architecture/entity-history.md):
//! a strip from the edge it rounds or bevels, a corner's faces from the
//! vertex. Trims of the supports are pieces of them, said by the operators
//! that cut them.

use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::precision::EntityHandle;
use popkern_core::topology::entity_history::{Origin, Source};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

use crate::construct::EdgeGeometry;
use crate::types::CornerPatchInfo;

/// Each blended edge's strip and what it is made from.
pub(crate) struct Strips(Vec<(FaceHandle, Origin)>);

impl Strips {
    /// The strips `faces` built on `input`, by the index of their edge.
    pub(crate) fn of(
        input: &BRep,
        edges: &[EdgeGeometry],
        faces: impl Iterator<Item = (usize, FaceHandle)>,
    ) -> Self {
        let mut strips: Vec<(usize, FaceHandle)> = faces.collect();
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

/// Say of each corner patch `body` still has that it closes its vertex:
/// one grown from scraps of the faces round the corner is no piece of them.
pub(crate) fn state_corners(
    body: &mut BRep,
    input: &BRep,
    edges: &[EdgeGeometry],
    patches: &[CornerPatchInfo],
) {
    for patch in patches {
        let meets = |e: &&EdgeGeometry| {
            [e.analysis.vertex_start, e.analysis.vertex_end].contains(&patch.vertex)
        };
        let edges = edges.iter().filter(meets).map(|e| e.analysis.edge);
        let cause = corner_cause(input, patch.vertex, edges);
        body.set_origin(patch.face, Origin::From(cause));
    }
}

/// Say where the faces of `body` still without an answer came from: a
/// repair gave each a blend's surface after the strips and corners were
/// said. One on a strip's surface is of that strip's edge, any other of
/// the blended end nearest it.
pub(crate) fn state_repaired(body: &mut BRep, input: &BRep, edges: &[EdgeGeometry]) {
    keep_to_surfaces(body, input);
    let unsaid: Vec<FaceHandle> = body
        .faces
        .keys()
        .filter(|&f| body.origin(f.into()) == Origin::Unstated)
        .collect();
    for face in unsaid {
        let Some(on) = body.faces[face].surface.as_ref() else {
            continue;
        };
        let strip = edges.iter().find(|e| e.surface == on.geometry);
        let cause: Option<EntityHandle> = match strip {
            Some(edge) => Some(edge.analysis.edge.into()),
            None => nearest_end(body, face, input, edges).map(Into::into),
        };
        if let Some(cause) = cause {
            body.set_origin(face, Origin::From(input.sources_of([cause])));
        }
    }
}

/// Hold each face of `body` said to be a piece of faces to those whose
/// surface it is on. The surgery joins a face with scraps of its neighbours
/// (a corner's flap, a run-off strip) and leaves every support's surface as
/// it was; a face on none of them is left without an answer.
fn keep_to_surfaces(body: &mut BRep, input: &BRep) {
    let of_input: Vec<(FaceHandle, Vec<Source>)> = input
        .faces
        .keys()
        .map(|f| (f, input.sources_of([f.into()])))
        .collect();
    let faces: Vec<FaceHandle> = body.faces.keys().collect();
    for face in faces {
        let Origin::Piece(of) = body.origin(face.into()) else {
            continue;
        };
        let Some(on) = body.faces[face].surface.as_ref() else {
            continue;
        };
        let same = |f: FaceHandle| {
            let surface = input.faces[f].surface.as_ref();
            surface.is_some_and(|s| s.geometry == on.geometry)
        };
        let holds = |source: &Source| {
            let known =
                |(f, sources): &(FaceHandle, Vec<Source>)| sources.contains(source) && same(*f);
            of_input.iter().any(known)
        };
        let kept: Vec<Source> = of.iter().copied().filter(holds).collect();
        if kept.is_empty() {
            body.set_origin(face, Origin::Unstated);
        } else if kept.len() < of.len() {
            body.set_origin(face, Origin::Piece(kept));
        }
    }
}

/// What each face of a blended body is, once its strips and corners are
/// built. The stages after that settle corners and take up scraps by joining
/// them into the faces beside, which stay what they were.
pub(crate) struct FaceOrigins(Vec<(FaceHandle, Origin)>);

impl FaceOrigins {
    pub(crate) fn of(body: &BRep) -> Self {
        let faces = body.faces.keys();
        Self(faces.map(|f| (f, body.origin(f.into()))).collect())
    }

    /// Say so again of the faces `body` still has.
    pub(crate) fn state(self, body: &mut BRep) {
        for (face, origin) in self.0 {
            if body.faces.contains_key(face) {
                body.set_origin(face, origin);
            }
        }
    }
}

/// Say of every edge and vertex round the new faces of `body` that it is
/// only where they meet their neighbours. The surgery builds rails and rims
/// on the handles of edges it takes away, and they are no pieces of those.
pub(crate) fn state_boundaries(body: &mut BRep) {
    let new: HashSet<FaceHandle> = body
        .faces
        .keys()
        .filter(|&f| matches!(body.origin(f.into()), Origin::From(_) | Origin::New))
        .collect();
    let round: Vec<EntityHandle> = body
        .half_edges
        .iter()
        .filter(|(h, _)| body.fin_face(*h).is_some_and(|f| new.contains(&f)))
        .flat_map(|(_, fin)| [fin.edge.into(), fin.origin.into()])
        .collect();
    for entity in round {
        body.set_origin(entity, Origin::Between);
    }
}

/// The end of a blended edge nearest `face`'s boundary.
fn nearest_end(
    body: &BRep,
    face: FaceHandle,
    input: &BRep,
    edges: &[EdgeGeometry],
) -> Option<VertexHandle> {
    let boundary = body.face_outer_loop_positions(face);
    edges
        .iter()
        .flat_map(|e| [e.analysis.vertex_start, e.analysis.vertex_end])
        .filter_map(|v| {
            let at = input.vertices.get(v)?.position;
            let gaps = boundary.iter().map(|p| p.distance_to(&at));
            Some((v, gaps.fold(f64::INFINITY, f64::min)))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(v, _)| v)
}

/// The strips built whole, a closed rim's or a tangent chain's, with no
/// ends to trim.
#[derive(Default)]
pub(crate) struct WholeStrips {
    strips: Vec<(usize, FaceHandle)>,
    supports: Vec<FaceHandle>,
}

impl WholeStrips {
    /// `strip` was built on `edge`, the edge at `index`.
    pub(crate) fn add(&mut self, index: usize, strip: FaceHandle, edge: &EdgeGeometry) {
        self.strips.push((index, strip));
        self.supports
            .extend([edge.analysis.face_1, edge.analysis.face_2]);
    }

    /// Each strip and the index of its edge.
    pub(crate) fn strips(&self) -> impl Iterator<Item = (usize, FaceHandle)> + '_ {
        self.strips.iter().copied()
    }

    /// The strips and their supports, which the sliver absorption after
    /// the pipeline must leave alone.
    pub(crate) fn protected(&self) -> impl Iterator<Item = FaceHandle> + '_ {
        let strips = self.strips.iter().map(|(_, strip)| *strip);
        strips.chain(self.supports.iter().copied())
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
