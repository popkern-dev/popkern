//! Error types for shell and offset operations.

use crate::types::JoinStyle;
use popkern_core::error::{CoreError, ValidationError};
use popkern_core::topology::{EdgeHandle, FaceHandle, VertexHandle};
use thiserror::Error;

/// One gap edge the requested join style could not close (PK-325).
#[derive(Debug, Clone)]
pub struct JoinDecline {
    /// The edge in the INPUT body whose gap could not be joined.
    pub edge: EdgeHandle,
    /// Why the join declined, in mechanism terms.
    pub mechanism: String,
    /// Whether [`JoinStyle::Arc`] is the working alternative for this
    /// edge (named per design §5: intersection-join declines point the
    /// caller at the rolling-ball fill).
    pub arc_alternative: bool,
}

/// Errors that can occur during shell/offset operations.
#[derive(Debug, Error)]
pub enum ShellError {
    /// No faces available to offset.
    #[error("no faces to offset")]
    NoFaces,

    /// Every face failed during offset computation.
    #[error("all faces failed")]
    AllFacesFailed {
        /// Per-face failure details.
        failures: Vec<(FaceHandle, String)>,
    },

    /// The offset skin globally self-intersects (distinct surface
    /// regions offset onto colliding positions) and the caller asked
    /// for [`crate::TrimPolicy::Decline`], or the trim stage could not
    /// remove and re-close the region. Each report is a reproducible
    /// record of one detected collision.
    #[error(
        "offset skin self-intersects: {} region(s) detected ({policy_note})",
        regions.len()
    )]
    SelfIntersecting {
        /// One report per detected face-pair collision curve.
        regions: Vec<TrimRegionReport>,
        /// Why this is an error: the Decline policy, or the trim
        /// mechanism's specific failure.
        policy_note: String,
    },

    /// The requested offset distance exceeds what the geometry can support.
    #[error(
        "offset {requested:.6} exceeds the maximum {max_safe:.6} supported by the \
         geometry ({binding})"
    )]
    OffsetTooLarge {
        /// The offset/thickness the caller asked for.
        requested: f64,
        /// Estimated largest magnitude this geometry supports.
        max_safe: f64,
        /// Human-readable description of the binding entity (the face or
        /// edge that constrains the offset).
        binding: String,
    },

    /// A face's offset could only be approximated and the approximation
    /// missed the requested tolerance even at the finest sampling grid.
    #[error(
        "offset of face {face:?} could not be approximated within tolerance: \
         achieved {achieved:.3e}, requested {requested:.3e}"
    )]
    ApproximationOutOfTolerance {
        /// The face whose offset approximation missed tolerance.
        face: FaceHandle,
        /// Measured maximum deviation of the approximation.
        achieved: f64,
        /// The tolerance the approximation had to meet.
        requested: f64,
    },

    /// The assembled result failed structural validation; serving it
    /// would hand the caller a broken body, so the operation declines
    /// instead (the input model is untouched).
    #[error(
        "result failed structural validation with {} error(s); first: {}",
        errors.len(),
        errors.first().map(|e| e.to_string()).unwrap_or_default()
    )]
    ValidationFailed {
        /// The structural validation errors found on the assembled result.
        errors: Vec<ValidationError>,
    },

    /// The material side of a component could not be measured, so
    /// offset directions have no meaning for it.
    #[error(
        "cannot resolve which side of the body is material (component \
         containing face {face:?}); offset direction is undefined"
    )]
    MaterialSenseUnresolved {
        /// A seed face of the unresolvable component.
        face: FaceHandle,
    },

    /// The input sheet has free boundary half-edges and the operation
    /// cannot yet close them with side walls. Temporary containment:
    /// open-rim closure lands with the topology-changing join stage
    /// (docs/architecture/solid-offset-shell-design.md §5, PK-325).
    #[error(
        "input sheet has {free_half_edges} free boundary half-edge(s); \
         closing open rims into side walls is not yet supported"
    )]
    OpenBoundary {
        /// Number of half-edges with no owning loop.
        free_half_edges: usize,
    },

    /// One or more gap edges could not be closed by the requested join
    /// style. Transactional: no partial-join body is served — the input
    /// model is untouched (design §5 Stage 3, PK-325).
    #[error(
        "{style:?} join failed on {} gap edge(s); first: edge {:?} — {}{}",
        declines.len(),
        declines.first().map(|d| d.edge),
        declines.first().map(|d| d.mechanism.as_str()).unwrap_or_default(),
        if declines.first().is_some_and(|d| d.arc_alternative) {
            " (JoinStyle::Arc serves this edge)"
        } else {
            ""
        }
    )]
    JoinFailed {
        /// The join style that was in effect.
        style: JoinStyle,
        /// Every gap edge that declined, with its mechanism.
        declines: Vec<JoinDecline>,
    },

    /// The result would touch itself: two of its faces meet without
    /// sharing topology (a thin wall closed exactly at this
    /// thickness). Non-manifold in fact, so the shell declines with the
    /// contact as a boolean declines a non-manifold result; a smaller
    /// thickness keeps the wall, a larger one trims it away.
    #[error(
        "the result touches itself at ({:.6}, {:.6}, {:.6}) between faces {:?} and {:?} \
         (a wall closes exactly at this thickness)",
        location.x, location.y, location.z, faces.0, faces.1
    )]
    SelfContact {
        /// A point of the contact.
        location: popkern_core::geometry::Point3,
        /// The two faces of the result that touch there.
        faces: (FaceHandle, FaceHandle),
    },

    /// A body with voids leaves several walls, and nothing says which stands
    /// in which.
    #[error("the walls of a body with voids could not be told apart: {0}")]
    LumpsUnsorted(Box<popkern_bool::BoolError>),

    /// A topological inconsistency was encountered.
    #[error("topology: {0}")]
    Topology(String),

    /// An error propagated from popkern-core.
    #[error("core: {0}")]
    Core(#[from] CoreError),

    /// A cancellation token fired (PK-276, §17-style clean
    /// termination): the operation stopped between stages and the
    /// caller's model is unchanged — a cancelled shell is
    /// indistinguishable from one that failed before writing.
    #[error("shell operation cancelled by token")]
    Cancelled,
}

impl std::fmt::Display for ShellWarning {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ShellWarning::FaceOffsetApproximated {
                face,
                achieved_deviation,
            } => write!(
                f,
                "the offset of face {face:?} was approximated \
                 (maximum deviation {achieved_deviation:.3e})"
            ),
            ShellWarning::FaceAutoRemoved { face, reason } => {
                write!(f, "face {face:?} was removed: {reason}")
            }
            ShellWarning::JoinStyleDowngraded { vertex, mechanism } => write!(
                f,
                "rounded joins are not available on this body (corner at \
                 vertex {vertex:?}: {mechanism}); sharp intersection joins \
                 were used instead"
            ),
            ShellWarning::JoinStyleDowngradedAtEdge { edge, mechanism } => write!(
                f,
                "rounded joins are not available on this body (edge \
                 {edge:?}: {mechanism}); sharp intersection joins were \
                 used instead"
            ),
            ShellWarning::ConeApexSharp { vertex } => write!(
                f,
                "the cone tip at vertex {vertex:?} stays sharp (no rounded cap)"
            ),
            ShellWarning::FaceCollapsed { faces, mechanism } => write!(
                f,
                "{} face(s) vanished at this offset distance ({mechanism})",
                faces.len()
            ),
            ShellWarning::FreeFormFoldScan {
                faces,
                boxes_examined,
                truncated,
            } => {
                if *truncated {
                    write!(
                        f,
                        "{faces} free-form offset face(s) were checked for self-folding; \
                         the scan hit its subdivision budget ({boxes_examined} box pairs) \
                         — no fold was found, but coverage is partial"
                    )
                } else {
                    write!(
                        f,
                        "{faces} free-form offset face(s) were checked for self-folding \
                         and came back clean ({boxes_examined} box pairs examined)"
                    )
                }
            }
            ShellWarning::RegionTrimmed {
                removed_faces,
                welded_seams,
                regions,
            } => write!(
                f,
                "self-intersecting offset material was trimmed away \
                 ({} collision(s), {removed_faces} face(s) removed, \
                 {welded_seams} seam(s) re-closed)",
                regions.len()
            ),
            ShellWarning::ConvexCavity { declined } => write!(
                f,
                "shelled as the convex body less its cavity (skin path declined: {declined})"
            ),
        }
    }
}

/// Non-fatal warnings produced during shell operations.
#[derive(Debug, Clone)]
pub enum ShellWarning {
    /// A face's offset surface was approximated (e.g. NURBS fallback).
    FaceOffsetApproximated {
        /// The face whose offset was approximated.
        face: FaceHandle,
        /// Measured maximum deviation of the approximation from the
        /// exact offset (mid-sample check at the final sampling grid).
        achieved_deviation: f64,
    },
    /// A face was automatically removed because its offset failed.
    FaceAutoRemoved {
        /// The face that was removed.
        face: FaceHandle,
        /// Reason for removal.
        reason: String,
    },
    /// A skin requested [`JoinStyle::Arc`] but reached a gap-vertex
    /// class the arc machinery does not yet serve; the whole skin fell
    /// back to [`JoinStyle::Intersection`]. Temporary containment: the
    /// commercial-grade replacement is the PK-326 vertex-join stage.
    JoinStyleDowngraded {
        /// A vertex of the blocking class in the input body.
        vertex: VertexHandle,
        /// The vertex class in mechanism terms (e.g. mixed
        /// convex/concave corner, rim vertex with gap edges).
        mechanism: String,
    },
    /// A skin requested [`JoinStyle::Arc`] but a gap edge has no
    /// uniform rolling-ball window (variable convexity or variable
    /// per-face distance along the edge — the E4 class); the whole
    /// skin fell back to [`JoinStyle::Intersection`]. Temporary
    /// containment: variable-distance joins are recorded design
    /// exploration (design §10 E4).
    JoinStyleDowngradedAtEdge {
        /// The blocking edge in the input body.
        edge: EdgeHandle,
        /// The edge class in mechanism terms.
        mechanism: String,
    },
    /// A cone-point vertex (surface apex) stays sharp under
    /// [`JoinStyle::Arc`]: the Minkowski-faithful result would cap it
    /// with a sphere window (PK-326). Edge joins elsewhere on the body
    /// are unaffected.
    ConeApexSharp {
        /// The apex vertex in the input body.
        vertex: VertexHandle,
    },
    /// The skin path declined and the body, convex, was shelled as
    /// itself less its cavity: the intersection of its kept faces'
    /// offset regions (PK-1212; `convex_cavity.rs`).
    ConvexCavity {
        /// Why the skin path declined.
        declined: String,
    },
    /// A connected group of faces vanished at this offset distance
    /// (the offset exceeds the feature's local size — e.g. a thin rib
    /// under erosion) and was dissolved through Euler operators; the
    /// surviving skin is the true Minkowski result. PK-326 row 477.
    FaceCollapsed {
        /// The vanished faces in the input body (sorted).
        faces: Vec<FaceHandle>,
        /// How the collapse was measured and resolved.
        mechanism: String,
    },
    /// The free-form (NURBS/Gregory) offset faces were checked for
    /// global self-folding by the numeric distance-map tier (PK-327
    /// tier 3) and came back clean. Analytic faces never enter this
    /// tier — its presence on an all-analytic body is a routing
    /// defect, and the corpus pins exactly that.
    FreeFormFoldScan {
        /// Free-form offset faces scanned.
        faces: usize,
        /// Total subdivision box pairs the scans examined (PK-329
        /// observability: the tier's cost driver, budget-gated at
        /// 200k boxes per face pair).
        boxes_examined: usize,
        /// True when any scan hit its box budget before certifying —
        /// the clean verdict is then a LOWER BOUND, not a clean bill,
        /// and the caller records it instead of silently serving
        /// (PK-329: the flag used to be dropped on the floor).
        truncated: bool,
    },
    /// A globally self-intersecting region of the offset skin was
    /// removed and the skin re-closed along the exact intersection
    /// curves (PK-327). The served body is the true Minkowski result.
    RegionTrimmed {
        /// Faces removed as unrealized (post-split count).
        removed_faces: usize,
        /// Intersection-curve seams welded during re-closure.
        welded_seams: usize,
        /// The detected collisions that drove the trim.
        regions: Vec<TrimRegionReport>,
    },
}

/// A reproducible record of one detected global self-intersection:
/// two faces of the assembled offset result whose surfaces cross
/// transversally (PK-327 §7 diagnostics).
#[derive(Debug, Clone)]
pub struct TrimRegionReport {
    /// First face of the colliding pair (assembled-result handle).
    pub face_a: FaceHandle,
    /// Second face of the colliding pair.
    pub face_b: FaceHandle,
    /// A point on the intersection curve (curve midpoint).
    pub witness: popkern_core::geometry::Point3,
    /// Chord-estimated length of the clipped intersection curve.
    pub curve_length: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shell_error_display() {
        let err = ShellError::NoFaces;
        assert_eq!(err.to_string(), "no faces to offset");
    }

    #[test]
    fn shell_error_all_faces_failed() {
        let err = ShellError::AllFacesFailed { failures: vec![] };
        assert!(err.to_string().contains("all faces failed"));
    }

    #[test]
    fn shell_error_offset_too_large() {
        let err = ShellError::OffsetTooLarge {
            requested: 5.0,
            max_safe: 3.2,
            binding: "edge between Face#3 and Face#7".into(),
        };
        let msg = err.to_string();
        assert!(msg.contains('5') && msg.contains("3.2"), "{msg}");
        assert!(msg.contains("Face#3"), "{msg}");
    }

    #[test]
    fn shell_error_validation_failed_reports_first() {
        let err = ShellError::ValidationFailed {
            errors: vec![ValidationError::DanglingReference {
                what: popkern_core::error::DanglingKind::EmptyShell {
                    shell: Default::default(),
                },
            }],
        };
        let msg = err.to_string();
        assert!(
            msg.contains("1 error(s)") && msg.contains("contains no face"),
            "{msg}"
        );
    }

    #[test]
    fn shell_error_open_boundary() {
        let err = ShellError::OpenBoundary { free_half_edges: 4 };
        assert!(err.to_string().contains("4 free boundary"));
    }

    #[test]
    fn shell_error_approximation_out_of_tolerance() {
        let err = ShellError::ApproximationOutOfTolerance {
            face: Default::default(),
            achieved: 1e-3,
            requested: 1e-6,
        };
        let msg = err.to_string();
        assert!(
            msg.contains("1.000e-3") && msg.contains("1.000e-6"),
            "{msg}"
        );
    }

    #[test]
    fn shell_error_topology() {
        let err = ShellError::Topology("broken edge".into());
        assert!(err.to_string().contains("broken edge"));
    }

    #[test]
    fn shell_error_from_core() {
        let core_err = CoreError::InvalidHandle("test".into());
        let err: ShellError = core_err.into();
        assert!(matches!(err, ShellError::Core(_)));
    }

    #[test]
    fn shell_warning_variants() {
        let w1 = ShellWarning::FaceOffsetApproximated {
            face: Default::default(),
            achieved_deviation: 1e-7,
        };
        let w2 = ShellWarning::FaceAutoRemoved {
            face: Default::default(),
            reason: "test".into(),
        };
        // Just verify they can be constructed and debug-printed.
        let _ = format!("{w1:?}");
        let _ = format!("{w2:?}");
    }
}
