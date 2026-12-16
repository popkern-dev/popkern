//! The typed evidence some bool decisions carry.

use popkern_core::euler::EulerError;

use super::BoolError;

/// Which post-construction search found a contact the construction
/// missed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MissedContactSearch {
    /// Two shells touching (`shell_contacts`).
    Shell,
    /// One shell touching itself (`self_contacts`).
    SelfContact,
}

impl std::fmt::Display for MissedContactSearch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Shell => "shell",
            Self::SelfContact => "self",
        })
    }
}

/// Why the general policy's glue declined.
#[derive(Debug, Clone)]
pub enum GeneralDeclineCause {
    /// The glue ran and the glued body failed validation.
    GluedInvalid(popkern_core::error::ValidationError),
    /// The glue itself declined.
    GlueFailed(EulerError),
}

impl std::fmt::Display for GeneralDeclineCause {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::GluedInvalid(issue) => write!(f, "glued body invalid: {issue}"),
            Self::GlueFailed(e) => write!(f, "{e}"),
        }
    }
}

/// A body's entity counts, as the shortcut oracle compares them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BodyCounts {
    /// Vertices.
    pub vertices: usize,
    /// Edges.
    pub edges: usize,
    /// Faces.
    pub faces: usize,
    /// Back shells.
    pub shells: usize,
}

impl std::fmt::Display for BodyCounts {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "V{}E{}F{}S{}",
            self.vertices, self.edges, self.faces, self.shells
        )
    }
}

/// What the shortcut oracle found running the general path beside a
/// shortcut's answer.
#[derive(Debug, Clone)]
pub enum OracleVerdict {
    /// Both served: probes classified against each body.
    Compared {
        /// Probes classified.
        probes: usize,
        /// Probes the two bodies classify differently.
        mismatched: usize,
        /// The shortcut's body.
        short: BodyCounts,
        /// The general path's body.
        general: BodyCounts,
    },
    /// Both declined.
    BothDeclined,
    /// The shortcut served; the general path declined.
    GeneralDeclined {
        /// The shortcut's body.
        short: BodyCounts,
        /// The general path's decline.
        error: BoolError,
    },
    /// The general path served; the shortcut declined.
    ShortDeclined {
        /// The general path's body.
        general: BodyCounts,
        /// The shortcut's decline.
        error: BoolError,
    },
}

impl std::fmt::Display for OracleVerdict {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Compared {
                probes,
                mismatched,
                short,
                general,
            } => write!(
                f,
                "{} probes={probes} mismatched={mismatched} short={short} general={general}",
                if *mismatched == 0 {
                    "agree"
                } else {
                    "disagree"
                }
            ),
            Self::BothDeclined => f.write_str("agree both-declined"),
            Self::GeneralDeclined { short, error } => {
                write!(f, "disagree general-declined short={short} ({error})")
            }
            Self::ShortDeclined { general, error } => {
                write!(f, "disagree short-declined general={general} ({error})")
            }
        }
    }
}

impl OracleVerdict {
    /// Whether the shortcut and the general path disagree.
    pub fn disagrees(&self) -> bool {
        match self {
            Self::Compared { mismatched, .. } => *mismatched > 0,
            Self::BothDeclined => false,
            Self::GeneralDeclined { .. } | Self::ShortDeclined { .. } => true,
        }
    }
}
