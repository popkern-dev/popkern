//! What a run over the near faces alone got wrong, against the whole bodies.

use popkern_core::topology::{EdgeHandle, FaceHandle};

/// A face or an edge taken as far from the meeting of two bodies that was not.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ScopeFault {
    /// An intersection curve lies on it.
    #[error("a record lies on far face {face:?}")]
    CurveOnFarFace {
        /// The face.
        face: FaceHandle,
    },
    /// The result holds it, and the operation leaves it out.
    #[error("far face {face:?} is in the result")]
    Kept {
        /// The face.
        face: FaceHandle,
    },
    /// The result does not hold it as it was.
    #[error("far face {face:?} is not carried unchanged into the result: {nearest}")]
    NotCarried {
        /// The face.
        face: FaceHandle,
        /// The face of the result most like it.
        nearest: CarryMiss,
    },
    /// An edge between near and far faces was split.
    #[error("frontier edge {edge:?} did not survive unsplit")]
    FrontierSplit {
        /// The edge.
        edge: EdgeHandle,
    },
}

/// The result's face most like one that did not come through, if any is of
/// its kind of surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CarryMiss {
    /// The far face's loop vertices.
    pub vertices: usize,
    /// The nearest face, its loop vertices, and how far the far face's
    /// worst vertex stands from any of them.
    pub nearest: Option<(FaceHandle, usize, f64)>,
}

impl std::fmt::Display for CarryMiss {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.nearest {
            Some((face, vertices, off)) => write!(
                f,
                "nearest {face:?} has {vertices} loop vertices to its {}, the worst {off:.3e} off",
                self.vertices
            ),
            None => f.write_str("no face of its kind in the result"),
        }
    }
}
