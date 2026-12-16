//! Why a face's chart subdivision is unwalkable (each issue routes the
//! face to the 3D-Newell walker).

/// A structural defect that makes the face's chart subdivision
/// unwalkable; any issue routes the face to the 3D-Newell walker.
#[derive(Debug, Clone, PartialEq)]
pub enum SubdivisionIssue {
    /// No embedding source produced a UV run for this half-edge (I1).
    MissingEmbedding(usize),
    /// The chart is periodic in v — outside the implemented scope.
    VPeriodicChart,
    /// The anchored interior spans more than one period (I2).
    ChartOverwrap {
        /// The interior's span.
        span: f64,
        /// The chart's period.
        period: f64,
    },
    /// A node away from the chart seam produced >1 branch cluster (I2).
    BranchSplitOffSeam {
        /// The node.
        node: usize,
    },
    /// A seam half-edge could not be aligned to a chart border (I2).
    SeamBorderMisfit {
        /// The half-edge.
        he: usize,
    },
    /// In-degree != out-degree at a branch point (I4).
    DegreeImbalance {
        /// The node.
        node: usize,
        /// The branch cluster.
        branch: u32,
        /// Half-edges arriving.
        arrivals: usize,
        /// Half-edges departing.
        departures: usize,
    },
    /// An imbalanced arrival-only point lies on another registered
    /// half-edge's run interior — an uncompleted T-junction (I3).
    UnsplitTJunction {
        /// The node.
        node: usize,
    },
    /// Two departures at one branch point leave along the same chart
    /// segment (I5 — duplicate/overlap records).
    DuplicateChartSegment(usize, usize),
    /// The seam/component balance search exceeded its config budget.
    SeamSearchExhausted,
    /// A zero-extent or graze drop touched a pole node: the face
    /// carries degenerate pole-border topology (full-sphere BReps
    /// hold zero-length pole edges) whose semantics the pole-azimuth
    /// rotation does not model — recorded fallback.
    SingularAdjacentDegeneracy {
        /// The pole node.
        node: usize,
    },
}

impl std::fmt::Display for SubdivisionIssue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingEmbedding(h) => write!(f, "no chart embedding for he {h}"),
            Self::VPeriodicChart => write!(f, "v-periodic chart (unimplemented scope)"),
            Self::ChartOverwrap { span, period } => {
                write!(f, "anchored interior spans {span:.4} > period {period:.4}")
            }
            Self::BranchSplitOffSeam { node } => {
                write!(f, "branch split at non-seam node {node}")
            }
            Self::SeamBorderMisfit { he } => write!(f, "seam he {he} misfits chart borders"),
            Self::DegreeImbalance {
                node,
                branch,
                arrivals,
                departures,
            } => write!(
                f,
                "degree imbalance at node {node} branch {branch}: {arrivals} in / {departures} out"
            ),
            Self::UnsplitTJunction { node } => write!(f, "unsplit T-junction at node {node}"),
            Self::DuplicateChartSegment(a, b) => {
                write!(f, "duplicate chart segment: he {a} vs he {b}")
            }
            Self::SeamSearchExhausted => write!(f, "seam balance search exceeded budget"),
            Self::SingularAdjacentDegeneracy { node } => {
                write!(f, "degenerate singular-row border topology at node {node}")
            }
        }
    }
}
