//! What an operation found wrong, as data: with what it was given, with the
//! result it built, with a trim, and with the pieces it put together.

use popkern_core::error::{CoreError, ValidationError};
use popkern_core::euler::EulerError;
use popkern_core::geometry::Point3;
use popkern_core::topology::{EdgeHandle, FaceHandle};

use super::Stage;
use crate::partition::BodySet;
use crate::validate::post_check::PostCheckFinding;

/// What is wrong with what an operation was given.
#[derive(Debug, Clone, thiserror::Error)]
pub enum InputFault {
    /// A body without a vertex to read a point from.
    #[error("solid has no vertices")]
    NoVertices,
    /// A body without a face.
    #[error("solid has no faces")]
    NoFaces,
    /// A face without a surface.
    #[error("body {body} face {face:?} has no surface")]
    FaceWithoutSurface {
        /// The body's index.
        body: usize,
        /// The face.
        face: FaceHandle,
    },
    /// An expression naming a body that was not given.
    #[error("the expression names body {named}, but the partition holds {held}")]
    NoSuchBody {
        /// The index named.
        named: usize,
        /// How many bodies there are.
        held: usize,
    },
    /// A body asked for as a sheet that is none.
    #[error("body {body} is not a sheet of the partition")]
    NotASheet {
        /// The body's index.
        body: usize,
    },
    /// Fewer bodies than the operation is between.
    #[error("multi-body boolean requires at least 2 bodies, not {given}")]
    TooFewBodies {
        /// The bodies given.
        given: usize,
    },
    /// A fit that is no distance.
    #[error("a fit is a distance in metres, not {0}")]
    Fit(f64),
    /// A shortest outline that is no length.
    #[error("the shortest outline is a length in metres, not {0}")]
    ShortestOutline(f64),
    /// A section face whose loop runs open.
    #[error("section loop does not close")]
    OpenSectionLoop,
    /// A body whose pieces share an edge or a vertex.
    #[error("{0}: its pieces cannot be taken apart")]
    PiecesShare(EulerError),
}

/// What is wrong with the body an operation built.
#[derive(Debug, Clone, thiserror::Error)]
pub enum ResultFault {
    /// It breaks a rule every body keeps.
    #[error("assembled result invalid: {0}")]
    Invalid(Box<ValidationError>),
    /// It breaks several.
    #[error("sheet result: {0:?}")]
    InvalidSheet(Vec<ValidationError>),
    /// The checks after the boolean found faults.
    #[error("{}", messages(.0))]
    Findings(Vec<PostCheckFinding>),
    /// A face without a complete trim.
    #[error("face {face:?} has no complete trim")]
    TrimMissing {
        /// The face.
        face: FaceHandle,
    },
    /// The trims that were missing could not be made.
    #[error("the missing trims could not be made: {0}")]
    TrimsNotMade(Box<CoreError>),
    /// Two closed bodies gave an open one.
    #[error("result of two closed operands carries {sides} free half-edge(s)")]
    Open {
        /// Sides of edges with no face beyond them.
        sides: usize,
    },
    /// Edges on curved faces have no curve.
    #[error("{edges} edge(s) of the result carry no curve on a curved face")]
    CurveMissing {
        /// How many.
        edges: usize,
    },
    /// Curves stand off their trims farther than the operation may admit.
    #[error("{edges} edge(s): curves and trims disagree past the growth bound")]
    TrimsPastGrowth {
        /// How many.
        edges: usize,
    },
    /// A curve stands off its trims farther than the body allows.
    #[error(
        "edge {edge:?}: its curve and trims disagree by {off:.3e}, past the body's limit {limit:.1e}"
    )]
    TrimsApart {
        /// The edge.
        edge: EdgeHandle,
        /// How far.
        off: f64,
        /// The body's largest allowed imprecision.
        limit: f64,
    },
    /// Loops wind round their charts and bound no region.
    #[error("face loops do not bound a region of their charts: {}", joined(.0))]
    LoopsWind(Vec<ValidationError>),
}

/// Why a body could not be trimmed along its own crossings.
#[derive(Debug, Clone, thiserror::Error)]
pub enum TrimFault {
    /// Every piece was to go.
    #[error("the whole body is unrealized: nothing would survive the trim")]
    NothingLeft,
    /// No piece kept stands where the operation put its skin.
    #[error("nothing of the offset skin stands its distance from the body")]
    NoSkinLeft,
    /// The pieces to go could not be taken out.
    #[error("region removal failed: {0}")]
    Removal(Box<CoreError>),
    /// A rim edge lost both its sides.
    #[error("rim edge {edge:?} has no surviving half-edge")]
    RimLost {
        /// The edge.
        edge: EdgeHandle,
    },
    /// A rim edge with no other to be joined to.
    #[error("rim edge {edge:?} has no opposing partner from {from:?} to {to:?}")]
    RimUnmatched {
        /// The edge.
        edge: EdgeHandle,
        /// Where it starts.
        from: Point3,
        /// Where it ends.
        to: Point3,
    },
    /// Two rim edges could not be joined.
    #[error("seam weld failed: {0}")]
    Weld(Box<CoreError>),
    /// The joined body breaks a rule every body keeps.
    #[error("welded body failed validation: {error} ({faces} faces, {open} open edges)")]
    Invalid {
        /// The first rule broken.
        error: Box<ValidationError>,
        /// The body's faces.
        faces: usize,
        /// Its open edges.
        open: usize,
    },
    /// The body's open edges are not the ones it had.
    #[error("trim changed the boundary set: {before} before, {after} after")]
    BoundaryChanged {
        /// Open edges before.
        before: usize,
        /// Open edges after.
        after: usize,
    },
}

/// Why the pieces of the bodies could not be put together.
#[derive(Debug, Clone, thiserror::Error)]
pub enum MergeFault {
    /// The cell complex could not be read.
    #[error("complex declined: {0}")]
    Complex(ComplexFault),
    /// A region whose bodies are not known.
    #[error("partition: region {region} has no membership")]
    RegionWithoutBodies {
        /// The region.
        region: usize,
    },
    /// A region no point was found in.
    #[error("partition: region {region} has no interior point")]
    RegionWithoutPoint {
        /// The region.
        region: usize,
    },
    /// An inner shell no other shell holds.
    #[error("partition: shell {shell} bounds a region from inside, but no other shell encloses it")]
    ShellUnheld {
        /// The shell.
        shell: usize,
    },
    /// An inner shell in a region of other bodies.
    #[error(
        "partition: shell {shell} lies in a region of other bodies ({held:?}) than its own ({own:?})"
    )]
    ShellMisplaced {
        /// The shell.
        shell: usize,
        /// The bodies of the region holding it.
        held: BodySet,
        /// Its own.
        own: BodySet,
    },
    /// A sheet's face lying on another body's.
    #[error("partition: sheet face {face:?} lies on a face of body {body}")]
    SheetOnFace {
        /// The sheet's face.
        face: FaceHandle,
        /// The other body's index.
        body: usize,
    },
    /// A sheet's face between regions of different bodies.
    #[error(
        "partition: sheet face {face} has sides in regions of different bodies ({ahead:?}, {behind:?})"
    )]
    SheetBetween {
        /// The face's index in the complex.
        face: usize,
        /// The bodies ahead of it.
        ahead: Option<BodySet>,
        /// The bodies behind it.
        behind: Option<BodySet>,
    },
    /// Nothing came out where something must.
    #[error("an empty result where the bodies leave something")]
    Vanished,
    /// A loop of a kept face could not be made.
    #[error("cellular loop: {0}")]
    Loop(Box<CoreError>),
    /// A touch could not be given its vertex.
    #[error("the touch at {at:?}: {why}")]
    Touch {
        /// Where the bodies touch.
        at: Point3,
        /// Why not.
        why: Box<EulerError>,
    },
    /// An edge none of its curve could be cut to, and a straight one leaves.
    #[error(
        "an edge's curve does not reach its ends, and a straight edge at {at:?} is {off:.3e} off it"
    )]
    EdgeOffItsCurve {
        /// The middle of the straight edge.
        at: Point3,
        /// How far it is from the curve.
        off: f64,
    },
    /// A piece of a sheet no point was found in.
    #[error("sheet piece {face:?} has no point inside it")]
    SheetPieceWithoutPoint {
        /// The piece.
        face: FaceHandle,
    },
    /// A wire's edge without a curve or an end.
    #[error("wire boolean: wire edge {edge:?} has no curve or no end")]
    WireEdgeBare {
        /// The edge.
        edge: EdgeHandle,
    },
    /// A wire's curve could not be met with a face.
    #[error("wire boolean: curve against face {face:?}: {why}")]
    WireNotMet {
        /// The face.
        face: FaceHandle,
        /// What the solver answered.
        why: Box<CoreError>,
    },
    /// Faces taken as far from the meeting were not (diagnostic runs only).
    #[error("local scope premise violated: {0}")]
    Scope(super::ScopeFault),
    /// A stage failed and left no reason.
    #[error("unknown error in boolean pipeline ({0:?})")]
    Unstated(Option<Stage>),
}

impl MergeFault {
    /// The part of the work that failed.
    pub fn stage(&self) -> &'static str {
        match self {
            Self::Complex(_)
            | Self::RegionWithoutBodies { .. }
            | Self::RegionWithoutPoint { .. }
            | Self::ShellUnheld { .. }
            | Self::ShellMisplaced { .. } => "Complex",
            Self::SheetOnFace { .. }
            | Self::SheetBetween { .. }
            | Self::Vanished
            | Self::EdgeOffItsCurve { .. }
            | Self::Loop(_) => "Merge",
            Self::Touch { .. } => "ContactVertex",
            Self::SheetPieceWithoutPoint { .. }
            | Self::WireEdgeBare { .. }
            | Self::WireNotMet { .. } => "Classification",
            Self::Scope(_) => "ScopeCompare",
            Self::Unstated(_) => "Unstated",
        }
    }
}

/// Why the cell complex declined. What it holds is the complex's own.
#[derive(Debug, Clone)]
pub struct ComplexFault(pub(crate) Box<crate::complex::pipeline::ComplexDecline>);

impl std::fmt::Display for ComplexFault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self.0)
    }
}

fn messages(findings: &[PostCheckFinding]) -> String {
    let all: Vec<&str> = findings.iter().map(|f| f.message.as_str()).collect();
    all.join("; ")
}

fn joined(errors: &[ValidationError]) -> String {
    let all: Vec<String> = errors.iter().map(ToString::to_string).collect();
    all.join("; ")
}
