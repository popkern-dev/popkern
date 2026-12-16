//! Quality findings: a valid body that is poor or suspect, typed with
//! its evidence (healing's detectors, FD2 S2). Each was a description
//! string before; each now carries what it measured.

use std::fmt;

use super::{DefectCategory, EntityRef, Severity};
use crate::geometry::Point3;
use crate::topology::{EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle};

/// The shape of a small face (how it degenerated).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SmallFaceKind {
    /// A face collapsed to a near-point (all vertices very close together).
    Pin,
    /// A very thin, elongated face.
    Sliver,
    /// A face that bridges two regions with near-zero width.
    Bridge,
    /// A narrow slot-shaped face.
    Slot,
    /// A generally small face that doesn't fit other categories.
    Micro,
}

impl fmt::Display for SmallFaceKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            SmallFaceKind::Pin => "pin",
            SmallFaceKind::Sliver => "sliver",
            SmallFaceKind::Bridge => "bridge",
            SmallFaceKind::Slot => "slot",
            SmallFaceKind::Micro => "micro",
        })
    }
}

/// Where a knot of a B-spline lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KnotSite {
    /// In an edge curve.
    Curve,
    /// In a surface's u direction.
    SurfaceU,
    /// In a surface's v direction.
    SurfaceV,
}

/// A dimension of a quality profile (`healing::quality`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum QualityMeasure {
    /// The largest gap between neighbouring faces' positions.
    MaxPositionGap,
    /// The largest normal angle across an edge, in degrees.
    MaxNormalAngleDegrees,
    /// The shortest edge.
    MinEdgeLength,
}

impl fmt::Display for QualityMeasure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            QualityMeasure::MaxPositionGap => "Max position gap",
            QualityMeasure::MaxNormalAngleDegrees => "Max normal angle (deg)",
            QualityMeasure::MinEdgeLength => "Min edge length",
        })
    }
}

/// A valid body's poor or suspect feature.
#[derive(Debug, Clone, PartialEq)]
pub enum QualityDefect {
    /// An edge shorter than the minimum length.
    ShortEdge {
        /// The edge.
        edge: EdgeHandle,
        /// Its length.
        length: f64,
        /// The minimum.
        min_length: f64,
    },
    /// An edge with no curve (legal: its geometry is its faces'
    /// intersection, but nothing measured it).
    MissingCurve {
        /// The edge.
        edge: EdgeHandle,
    },
    /// A face whose bounding box diagonal is under the threshold.
    SmallFace {
        /// The face.
        face: FaceHandle,
        /// How it degenerated.
        kind: SmallFaceKind,
        /// Its bounding box diagonal.
        diagonal: f64,
        /// The threshold.
        threshold: f64,
    },
    /// A zero-length edge at a surface singularity.
    SingularityEdge {
        /// The edge.
        edge: EdgeHandle,
        /// Its length.
        length: f64,
        /// The tolerance.
        tolerance: f64,
    },
    /// A surface with a near-degenerate parameterization point.
    DegenerateParameterPoint {
        /// The face.
        face: FaceHandle,
        /// The threshold its partial derivatives fell under.
        threshold: f64,
    },
    /// A surface whose parameter cells vary too much in area.
    ParameterDistortion {
        /// The face.
        face: FaceHandle,
        /// Largest over smallest cell area.
        ratio: f64,
        /// The threshold.
        threshold: f64,
    },
    /// A surface whose parameterization overlaps itself.
    SelfOverlappingParameterization {
        /// The face.
        face: FaceHandle,
    },
    /// A pcurve point outside its surface's parameter domain.
    PcurveOutsideDomain {
        /// The face.
        face: FaceHandle,
        /// The fin.
        half_edge: HalfEdgeHandle,
        /// The point.
        uv: (f64, f64),
    },
    /// Two non-adjacent edges of a loop pass within the tolerance
    /// (sampled).
    LoopNearSelfContact {
        /// The loop.
        loop_: LoopHandle,
        /// The two edges.
        edges: (EdgeHandle, EdgeHandle),
        /// Their sampled distance.
        distance: f64,
        /// The tolerance.
        tolerance: f64,
    },
    /// A periodic surface's face with no seam edge.
    MissingSeam {
        /// The face.
        face: FaceHandle,
        /// Periodic in u.
        periodic_u: bool,
        /// Periodic in v.
        periodic_v: bool,
    },
    /// A face at a surface singularity with no degenerate edge there.
    MissingSingularityEdge {
        /// The face.
        face: FaceHandle,
        /// The singular point.
        at: Point3,
    },
    /// An entity tolerance far coarser than the model's.
    CoarseTolerance {
        /// The entity.
        entity: EntityRef,
        /// Its tolerance.
        tolerance: f64,
        /// The model's linear tolerance.
        model: f64,
    },
    /// An entity tolerance far finer than the model's.
    FineTolerance {
        /// The entity.
        entity: EntityRef,
        /// Its tolerance.
        tolerance: f64,
        /// The model's linear tolerance.
        model: f64,
    },
    /// A vertex suspiciously near the origin (a transform artifact).
    NearOrigin {
        /// The vertex.
        vertex: VertexHandle,
        /// Its distance from the origin.
        distance: f64,
        /// The tolerance.
        threshold: f64,
    },
    /// An interior knot whose multiplicity drops continuity to C0 or C1.
    KnotDiscontinuity {
        /// The edge or face.
        entity: EntityRef,
        /// Where the knot lies.
        site: KnotSite,
        /// The knot's index.
        knot_index: usize,
        /// Its multiplicity.
        multiplicity: usize,
        /// The degree.
        degree: usize,
    },
    /// A quality profile's dimension failed.
    QualityDimension {
        /// The dimension.
        measure: QualityMeasure,
        /// What it measured.
        measured: f64,
        /// The profile's threshold.
        threshold: f64,
    },
}

impl QualityDefect {
    /// How severe.
    pub fn severity(&self) -> Severity {
        use QualityDefect as Q;
        match self {
            Q::LoopNearSelfContact { .. } => Severity::Error,
            Q::MissingCurve { .. }
            | Q::SingularityEdge { .. }
            | Q::FineTolerance { .. }
            | Q::NearOrigin { .. } => Severity::Info,
            Q::KnotDiscontinuity {
                multiplicity,
                degree,
                ..
            } if multiplicity < degree => Severity::Info,
            _ => Severity::Warning,
        }
    }

    /// What part of the model it concerns.
    pub fn category(&self) -> DefectCategory {
        use QualityDefect as Q;
        match self {
            Q::ShortEdge { .. }
            | Q::MissingCurve { .. }
            | Q::SmallFace { .. }
            | Q::SingularityEdge { .. } => DefectCategory::Degenerate,
            Q::LoopNearSelfContact { .. } => DefectCategory::Topological,
            Q::MissingSeam { .. }
            | Q::MissingSingularityEdge { .. }
            | Q::CoarseTolerance { .. }
            | Q::FineTolerance { .. }
            | Q::NearOrigin { .. }
            | Q::KnotDiscontinuity { .. } => DefectCategory::Import,
            Q::DegenerateParameterPoint { .. }
            | Q::ParameterDistortion { .. }
            | Q::SelfOverlappingParameterization { .. }
            | Q::PcurveOutsideDomain { .. }
            | Q::QualityDimension { .. } => DefectCategory::Geometric,
        }
    }

    /// The entities it names.
    pub fn entities(&self) -> Vec<EntityRef> {
        use QualityDefect as Q;
        match self {
            Q::ShortEdge { edge, .. }
            | Q::MissingCurve { edge }
            | Q::SingularityEdge { edge, .. } => {
                vec![EntityRef::Edge(*edge)]
            }
            Q::SmallFace { face, .. }
            | Q::DegenerateParameterPoint { face, .. }
            | Q::ParameterDistortion { face, .. }
            | Q::SelfOverlappingParameterization { face }
            | Q::MissingSeam { face, .. }
            | Q::MissingSingularityEdge { face, .. } => vec![EntityRef::Face(*face)],
            Q::PcurveOutsideDomain {
                face, half_edge, ..
            } => vec![EntityRef::Face(*face), EntityRef::HalfEdge(*half_edge)],
            Q::LoopNearSelfContact { loop_, edges, .. } => vec![
                EntityRef::Loop(*loop_),
                EntityRef::Edge(edges.0),
                EntityRef::Edge(edges.1),
            ],
            Q::CoarseTolerance { entity, .. }
            | Q::FineTolerance { entity, .. }
            | Q::KnotDiscontinuity { entity, .. } => vec![*entity],
            Q::NearOrigin { vertex, .. } => vec![EntityRef::Vertex(*vertex)],
            Q::QualityDimension { .. } => Vec::new(),
        }
    }

    /// The measured value, where there is one.
    pub fn measured_value(&self) -> Option<f64> {
        use QualityDefect as Q;
        match self {
            Q::ShortEdge { length, .. } | Q::SingularityEdge { length, .. } => Some(*length),
            Q::SmallFace { diagonal, .. } => Some(*diagonal),
            Q::ParameterDistortion { ratio, .. } => Some(*ratio),
            Q::LoopNearSelfContact { distance, .. } | Q::NearOrigin { distance, .. } => {
                Some(*distance)
            }
            Q::CoarseTolerance { tolerance, .. } | Q::FineTolerance { tolerance, .. } => {
                Some(*tolerance)
            }
            Q::KnotDiscontinuity { multiplicity, .. } => Some(*multiplicity as f64),
            Q::QualityDimension { measured, .. } => Some(*measured),
            _ => None,
        }
    }

    /// The threshold, where there is one.
    pub fn threshold(&self) -> Option<f64> {
        use QualityDefect as Q;
        match self {
            Q::ShortEdge { min_length, .. } => Some(*min_length),
            Q::SmallFace { threshold, .. }
            | Q::DegenerateParameterPoint { threshold, .. }
            | Q::ParameterDistortion { threshold, .. }
            | Q::NearOrigin { threshold, .. }
            | Q::QualityDimension { threshold, .. } => Some(*threshold),
            Q::SingularityEdge { tolerance, .. } | Q::LoopNearSelfContact { tolerance, .. } => {
                Some(*tolerance)
            }
            Q::CoarseTolerance { model, .. } | Q::FineTolerance { model, .. } => Some(*model),
            Q::KnotDiscontinuity { degree, .. } => Some(*degree as f64),
            _ => None,
        }
    }
}

impl fmt::Display for QualityDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        use QualityDefect as Q;
        match self {
            Q::ShortEdge {
                length, min_length, ..
            } => write!(
                f,
                "Edge length {length:.6} is below minimum {min_length:.6}"
            ),
            Q::MissingCurve { .. } => f.write_str("Edge has no curve geometry"),
            Q::SmallFace {
                kind,
                diagonal,
                threshold,
                ..
            } => write!(
                f,
                "Small face ({kind}): bounding box diagonal {diagonal:.6} is below threshold {threshold:.6}"
            ),
            Q::SingularityEdge { .. } => f.write_str("Zero-length edge at surface singularity"),
            Q::DegenerateParameterPoint { .. } => {
                f.write_str("Near-degenerate parameterization point detected")
            }
            Q::ParameterDistortion {
                ratio, threshold, ..
            } => write!(
                f,
                "Parameterization distortion: cell area ratio {ratio:.2} exceeds {threshold:.2}"
            ),
            Q::SelfOverlappingParameterization { .. } => {
                f.write_str("Self-overlapping parameterization on face")
            }
            Q::PcurveOutsideDomain { uv, .. } => write!(
                f,
                "Pcurve point ({:.4}, {:.4}) outside surface domain",
                uv.0, uv.1
            ),
            Q::LoopNearSelfContact { .. } => {
                f.write_str("Loop boundary self-intersection detected between non-adjacent edges")
            }
            Q::MissingSeam {
                periodic_u,
                periodic_v,
                ..
            } => {
                let direction = match (periodic_u, periodic_v) {
                    (true, true) => "u and v",
                    (true, false) => "u",
                    _ => "v",
                };
                write!(
                    f,
                    "Periodic surface (periodic in {direction}) has no seam edge; topology may have been lost during import"
                )
            }
            Q::MissingSingularityEdge { at, .. } => write!(
                f,
                "Face near a surface singularity at ({:.4}, {:.4}, {:.4}) but has no degenerate edge; singularity topology may have been lost during import",
                at.x, at.y, at.z
            ),
            Q::CoarseTolerance {
                tolerance, model, ..
            } => write!(
                f,
                "Entity tolerance {tolerance:.2e} is much larger than model tolerance {model:.2e} — possible import from a coarser system"
            ),
            Q::FineTolerance {
                tolerance, model, ..
            } => write!(
                f,
                "Entity tolerance {tolerance:.2e} is much tighter than model tolerance {model:.2e} — possible import from a finer system"
            ),
            Q::NearOrigin { distance, .. } => write!(
                f,
                "Vertex {distance:.2e} from the origin is suspiciously close to it — possible coordinate transform artifact"
            ),
            Q::KnotDiscontinuity {
                site,
                knot_index,
                multiplicity,
                degree,
                ..
            } => {
                let (what, suffix) = match site {
                    KnotSite::Curve => ("NURBS curve", ""),
                    KnotSite::SurfaceU => ("NURBS surface", " in u-direction"),
                    KnotSite::SurfaceV => ("NURBS surface", " in v-direction"),
                };
                let continuity = if multiplicity >= degree { "C0" } else { "C1" };
                write!(
                    f,
                    "{what} has {continuity} discontinuity{suffix} at interior knot index {knot_index} (multiplicity {multiplicity}, degree {degree}); possible conversion artifact"
                )
            }
            Q::QualityDimension {
                measure,
                measured,
                threshold,
            } => write!(
                f,
                "Quality check failed: {measure} measured {measured:.6}, threshold {threshold:.6}"
            ),
        }
    }
}
