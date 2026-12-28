//! Why a non-manifold Euler operator declined.

use crate::topology::{
    EdgeHandle, FaceHandle, HalfEdgeHandle, RadialOrderError, RegionHandle, ShellHandle,
    VertexHandle,
};

/// Why a non-manifold Euler operator declined. The body is unchanged.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum EulerError {
    /// A curve to imprint runs across none of the faces it was given.
    #[error("the curve lies on none of the faces at {at:?}")]
    OffTheFaces {
        /// A point of the curve.
        at: crate::geometry::Point3,
    },
    /// A vertex is not in the body.
    #[error("vertex {0:?} is not in the body")]
    UnknownVertex(VertexHandle),
    /// An edge is not in the body.
    #[error("edge {0:?} is not in the body")]
    UnknownEdge(EdgeHandle),
    /// A region is not in the body.
    #[error("region {0:?} is not in the body")]
    UnknownRegion(RegionHandle),
    /// The vertex is not an acorn (an isolated vertex held by a shell).
    #[error("vertex {vertex:?} is not an acorn")]
    NotAnAcorn {
        /// The vertex.
        vertex: VertexHandle,
    },
    /// The edge is not a wire edge held by a shell.
    #[error("edge {edge:?} is not a held wire edge")]
    NotAWireEdge {
        /// The edge.
        edge: EdgeHandle,
    },
    /// A wire edge from a vertex to itself.
    #[error("a wire edge from vertex {vertex:?} to itself")]
    DegenerateWireEdge {
        /// The vertex.
        vertex: VertexHandle,
    },
    /// The vertex lies in no shell of the region: it is held by another
    /// region's shell, or only faces whose sides face other regions
    /// reach it.
    #[error("vertex {vertex:?} does not lie in region {region:?}")]
    VertexNotInRegion {
        /// The vertex.
        vertex: VertexHandle,
        /// The region asked for.
        region: RegionHandle,
    },
    /// The wire would join two shells that both hold face sides: a
    /// shell's face sides are one surface connected through its edges,
    /// so faces joined only by a wire stay separate shells.
    #[error("a wire edge would join face shells {0:?} and {1:?}")]
    WireJoinsFaceShells(ShellHandle, ShellHandle),
    /// The two vertices to glue are one.
    #[error("vertex {vertex:?} cannot be glued to itself")]
    SameVertex {
        /// The vertex.
        vertex: VertexHandle,
    },
    /// The entities to glue lie further apart than the tolerance.
    #[error("not coincident: {distance:e} apart, tolerance {tolerance:e}")]
    NotCoincident {
        /// The measured distance (the largest, for curves).
        distance: f64,
        /// The tolerance it was judged against.
        tolerance: f64,
    },
    /// The two edges to glue are one.
    #[error("edge {edge:?} cannot be glued to itself")]
    SameEdge {
        /// The edge.
        edge: EdgeHandle,
    },
    /// The edge has no face use (glue faces' edges; a wire edge lying
    /// along a face edge goes with `kill_wire_edge`).
    #[error("edge {edge:?} has no face use")]
    NotAFaceEdge {
        /// The edge.
        edge: EdgeHandle,
    },
    /// The edges to glue do not end at the same two vertices.
    #[error(
        "edges {keep:?} and {gone:?} do not share their end vertices (glue the vertices first)"
    )]
    EdgeEndsDiffer {
        /// The edge kept.
        keep: EdgeHandle,
        /// The edge glued away.
        gone: EdgeHandle,
    },
    /// The merged ring's radial order is undecided.
    #[error("the glued ring's radial order is undecided: {0}")]
    RadialOrder(Box<RadialOrderError>),
    /// A wedge of the glued ring would lie between two regions: the
    /// faces cross there, which gluing does not decide.
    #[error("gluing edge {edge:?} puts the wedge between fins {fins:?} in regions {regions:?}")]
    RegionConflict {
        /// The edge kept.
        edge: EdgeHandle,
        /// The wedge's fins, in ring order.
        fins: (HalfEdgeHandle, HalfEdgeHandle),
        /// The regions of its two sides.
        regions: (RegionHandle, RegionHandle),
    },
    /// The fins are not a proper consecutive run of the edge's ring.
    #[error("the fins are not a consecutive run of edge {edge:?}'s ring")]
    NotARingRun {
        /// The edge.
        edge: EdgeHandle,
    },
    /// Whether a cell of the body holds a point of one of its shells is
    /// not known: they touch there.
    #[error("whether region {region:?} holds {at:?} is undecided")]
    CellUndecided {
        /// The cell.
        region: RegionHandle,
        /// The shell's point.
        at: crate::geometry::Point3,
    },
    /// Neither topology nor its pcurve tells which way a fin of the
    /// edge runs.
    #[error("the direction of fin {fin:?} along edge {edge:?} is not known")]
    FinSenseUnknown {
        /// The edge.
        edge: EdgeHandle,
        /// The fin.
        fin: HalfEdgeHandle,
    },
    /// Ungluing would leave a bounded region's shell in pieces.
    #[error("ungluing would split the boundary of region {region:?}")]
    UnglueSplitsRegion {
        /// The region.
        region: RegionHandle,
    },
    /// The faces' boundaries do not pair fin for fin, each running the
    /// other way between the same vertices along a coincident edge.
    #[error("faces {keep:?} and {gone:?} do not share their boundary")]
    FacesDoNotMatch {
        /// The face kept.
        keep: FaceHandle,
        /// The face glued away.
        gone: FaceHandle,
    },
    /// No side of the one face lies in the region of a side of the
    /// other: nothing lies between them to close.
    #[error("faces {keep:?} and {gone:?} do not face each other across one region")]
    FacesNotFacing {
        /// The face kept.
        keep: FaceHandle,
        /// The face glued away.
        gone: FaceHandle,
    },
    /// The face does not lie between two solids in different shells (a
    /// lamina, a sheet's face, a solid's boundary face), or a fin's sense
    /// along its edge is undecidable.
    #[error("face {face:?} is not an internal face between two solids")]
    NotAnInternalFace {
        /// The face.
        face: FaceHandle,
    },
    /// The shell does not hold both sides of a closed surface alone.
    #[error("shell {shell:?} does not hold a closed surface on both sides")]
    NotAClosedSurface {
        /// The shell.
        shell: ShellHandle,
    },
    /// The region is not bounded by one surface with another region's
    /// shell across every face of it.
    #[error("region {region:?} is not a face region")]
    NotAFaceRegion {
        /// The region.
        region: RegionHandle,
    },
    /// The general body has no manifold pieces to split into.
    #[error("not splittable into manifold pieces: {reason}")]
    NotSplittable {
        /// What stands in the way.
        reason: &'static str,
    },
    /// The fins given are not a closed cycle of distinct wire edges
    /// held by one shell.
    #[error("not a wire cycle: {reason}")]
    NotAWireCycle {
        /// What the cycle breaks.
        reason: &'static str,
    },
    /// A vertex loop cannot stand there: the point is off the face's
    /// surface, not strictly inside its trim, or on another vertex of
    /// it (PK-1116).
    #[error("no vertex loop on face {face:?}: {reason}")]
    NotOnFaceInterior {
        /// The face.
        face: FaceHandle,
        /// Why, with the measurement.
        reason: VertexLoopDecline,
    },
    /// The edge could not be split where a vertex touches its interior.
    #[error("edge {edge:?} could not be split at the touching vertex: {reason}")]
    EdgeSplit {
        /// The edge.
        edge: EdgeHandle,
        /// The split's decline.
        reason: String,
    },
    /// The loop is not a vertex loop whose vertex has no other use.
    #[error("loop {loop_:?} is not a lone vertex loop")]
    NotALoneVertexLoop {
        /// The loop.
        loop_: crate::topology::LoopHandle,
    },
    /// The face is not a lamina spanning a wire cycle: it has holes, its
    /// sides lie in different shells, or an edge of its loop has another
    /// use.
    #[error("face {face:?} is not a lamina on free edges")]
    NotALaminaFace {
        /// The face.
        face: FaceHandle,
    },
    /// No edge can be imprinted across the face between the two
    /// vertices (PK-1117): a vertex not on the face, visited twice by
    /// its loop, both on one hole, or the Euler step's own decline.
    #[error("no edge imprinted on face {face:?}: {reason}")]
    NotImprintable {
        /// The face.
        face: FaceHandle,
        /// Why.
        reason: String,
    },
    /// A side of an edge is needed where it stands: a loop has it, or the
    /// edge would be left with none.
    #[error("side {side:?} of an edge is in use")]
    SideInUse {
        /// The side.
        side: HalfEdgeHandle,
    },
    /// Loops cannot be joined or parted at the vertex (a pinch use,
    /// PK-1129).
    #[error("face {face:?}: the loops cannot be joined or parted there: {reason}")]
    NotJoinable {
        /// The face.
        face: FaceHandle,
        /// Why.
        reason: String,
    },
    /// The edge is not one an imprint made: it has more than two fins,
    /// or its fins do not bound one face or two faces of one surface.
    #[error("edge {edge:?} is not an imprinted edge: {reason}")]
    NotAnImprintedEdge {
        /// The edge.
        edge: EdgeHandle,
        /// Why.
        reason: String,
    },
}

/// Why no vertex loop was made ([`EulerError::NotOnFaceInterior`]).
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum VertexLoopDecline {
    /// The face is not in the body.
    #[error("unknown face")]
    UnknownFace,
    /// The point is not a place a vertex loop may stand.
    #[error("{0}")]
    Site(crate::error::VertexLoopRefusal),
    /// A vertex loop already stands there.
    #[error("vertex loop {loop_:?} already stands there")]
    Occupied {
        /// The loop standing there.
        loop_: crate::topology::LoopHandle,
    },
}
