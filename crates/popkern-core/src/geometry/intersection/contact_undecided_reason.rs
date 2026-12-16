//! Why the contact classifier left a contact undecided, as data
//! (`SurfaceContactKind::Undecided`): the reading behind the decline,
//! for the decision record and the boolean's error alike. Each renders
//! the text the classifier wrote when the reason was a string.

/// What one ring of the classifier read: the gap's sign changes round
/// it, its arcs within the tolerance, and the one sign it keeps off
/// those arcs (`None` when it takes both).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RingReading {
    /// Sign changes of the gap round the ring.
    pub sign_changes: usize,
    /// Arcs of the ring where the gap is within the tolerance.
    pub zero_arcs: usize,
    /// The gap's one sign off those arcs, when it keeps one.
    pub one_sign: Option<i8>,
}

impl std::fmt::Display for RingReading {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "({}, {}, {:?})",
            self.sign_changes, self.zero_arcs, self.one_sign
        )
    }
}

/// Why a contact is undecided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ContactUndecidedReason {
    /// Second order could not tell and the ring step is off
    /// (`Mechanism::ClassifierRing` disabled).
    RingStepOff,
    /// A ring's gap heights did not converge.
    RingNotConverged,
    /// The ring and the ring at half its radius read differently.
    RingsDisagree {
        /// The outer ring's radius.
        radius: f64,
        /// What the outer ring read.
        outer: RingReading,
        /// What the inner ring read.
        inner: RingReading,
    },
    /// Both rings agree, but on a pattern that is no contact kind (an
    /// odd number of sign changes).
    RingPatternUnread {
        /// Sign changes round the ring.
        sign_changes: usize,
        /// Arcs within the tolerance.
        zero_arcs: usize,
    },
}

impl std::fmt::Display for ContactUndecidedReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::RingStepOff => write!(f, "second order cannot tell (the ring step is off)"),
            Self::RingNotConverged => write!(f, "a ring height did not converge"),
            Self::RingsDisagree {
                radius,
                outer,
                inner,
            } => write!(
                f,
                "the ring at {radius:.3e} reads {outer}, at half that {inner}"
            ),
            Self::RingPatternUnread {
                sign_changes,
                zero_arcs,
            } => write!(
                f,
                "the ring's gap changes sign {sign_changes} times over {zero_arcs} zero arcs"
            ),
        }
    }
}
