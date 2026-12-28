//! Internal mechanism switches (foundations plan W6.1, W6.4): the
//! tangency foundations' mechanisms, and the alternatives a test must
//! select that were once environment switches.
//!
//! Each planned mechanism of the tangency foundations can be turned off
//! here, and only here, so a negative control can show it fails the
//! cases it exists for. Library code asks [`enabled`]; nothing in a
//! production build turns a mechanism off: [`with_disabled`] exists only
//! in this crate's tests and under the `negative-controls` feature
//! (which the crates' own test builds and the corpus enable), never in
//! the public API of a release build, and no environment variable reads
//! into it (behaviour does not depend on the environment).
//!
//! The switches are process-wide (a boolean's parallel stages run on
//! other threads); [`with_disabled`] holds a lock for its closure, so
//! controls in one process run one at a time.

use std::sync::atomic::{AtomicU64, Ordering};

/// A mechanism a negative control can turn off. Each names the module
/// that owns it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Mechanism {
    /// Records of one face pair meeting inside one another are split
    /// where they meet (popkern-bool `tolerance_zone/meetings.rs`).
    RecordMeetings,
    /// Point contacts are vertex-table candidates (popkern-bool
    /// `tolerance_zone/contact_candidates.rs`).
    ContactCandidates,
    /// The contact classifier's ring step decides a relative curvature
    /// eigenvalue under its floor (`contact_classify_ring.rs`).
    ClassifierRing,
    /// A boolean meeting in no curve is classified by its touches'
    /// sides (popkern-bool `operation_contact_sides.rs`).
    ContactSides,
    /// A result holding no contact where its operands' tangent crossing
    /// makes it pinch declines (popkern-bool `operation_tangent_pinch.rs`).
    TangentPinches,
    /// A record its faces are tangent along leaves the arrangement for
    /// the contact reading (popkern-bool `contact_curves.rs`).
    TangentRecordsToContacts,
    /// A result is glued where anything coincides before its contacts
    /// are read from the topology (popkern-bool
    /// `postprocess/zero_thickness.rs`).
    CoincidentGlueBeforeContacts,
    /// The cell complex decides a two-operand boolean's membership
    /// first, the cellular classifier its fallback (popkern-bool
    /// `complex/serve.rs`). Off, the cellular classifier decides first
    /// with the complex as its rescue: a test comparing the two
    /// classifiers on one cut selects it.
    ComplexPrimary,
    /// Plane × torus and coaxial × torus pairs intersect in closed form
    /// (`geometry/intersection/surface_surface_table.rs`). Off, they
    /// march: a test measuring the arms against marching selects it.
    AnalyticTorusIntersection,
    /// In builds with debug assertions, a journal mark keeps the body's
    /// geometry and reading the changes panics on a value changed without
    /// a stamp (`topology/edit_journal_shadow.rs`). Off, a test writing a
    /// field directly shows the panic is the shadow check's.
    EditJournalShadow,
    /// A topology operator checks the links it wrote in its
    /// neighbourhood (`euler/contract.rs` `verify_links`). Off, a fault
    /// injected into an operator is found only by a later validation.
    TopologyPostconditions,
    /// A blend's fitted corner caps are refitted onto their edges' curves
    /// (`BRep::conform_face_boundaries`). Off, a cap whose boundary
    /// approximates a rational arc leaves its edges off its face past
    /// the resolution and the blend declines.
    CapBoundaryConformance,
    /// An edge straying from faces that hold it on an exact iso-line (a
    /// strip's circle on a cylinder) takes that line as its curve
    /// (`BRep::adopt_exact_iso_curves`). Off, a sampled cubic 4e-4 off
    /// both faces stays and the blend declines.
    ExactIsoEdges,
    /// A body past the size box is refused at an operation's entry and
    /// exit and by validation (`topology/brep_extent.rs`). Off, it is
    /// served as if the resolution held there.
    SizeBox,
    /// Faces of two bodies that are one place are told before any pair is
    /// solved (popkern-bool `coincidence/detect.rs`). Off, no two are.
    SamePlaces,
    /// An edge bounding an area two bodies share is found where it lies in
    /// the other's face, whatever its curve, though the faces beside it
    /// only touch there (popkern-bool `coincidence/shared_area.rs`).
    SharedAreaEnds,
    /// Two pieces of a boolean's cut that are one edge are said to be one
    /// where they are made (popkern-bool `complex/links.rs`).
    EdgeLinks,
    /// Edges that bound nothing are taken out before the faces are walked
    /// (popkern-bool `merge/tiny_edges.rs`).
    TinyEdges,
    /// A face too thin to be one is cured by its kind (popkern-bool
    /// `slivers/`).
    SliverCures,
    /// Two cuts of an intersection curve are made one only where the curve
    /// stays within the reach from one to the other (popkern-bool `chains`).
    JoinedCutsOverlap,
}

impl Mechanism {
    /// Every mechanism, for audits.
    pub const ALL: [Mechanism; 20] = [
        Mechanism::RecordMeetings,
        Mechanism::ContactCandidates,
        Mechanism::ClassifierRing,
        Mechanism::ContactSides,
        Mechanism::TangentPinches,
        Mechanism::TangentRecordsToContacts,
        Mechanism::CoincidentGlueBeforeContacts,
        Mechanism::ComplexPrimary,
        Mechanism::AnalyticTorusIntersection,
        Mechanism::EditJournalShadow,
        Mechanism::TopologyPostconditions,
        Mechanism::CapBoundaryConformance,
        Mechanism::ExactIsoEdges,
        Mechanism::SizeBox,
        Mechanism::SamePlaces,
        Mechanism::SharedAreaEnds,
        Mechanism::EdgeLinks,
        Mechanism::TinyEdges,
        Mechanism::SliverCures,
        Mechanism::JoinedCutsOverlap,
    ];

    /// The mechanism's name (its variant's), as audits and the corpus
    /// harness spell it.
    pub fn name(self) -> &'static str {
        match self {
            Mechanism::RecordMeetings => "RecordMeetings",
            Mechanism::ContactCandidates => "ContactCandidates",
            Mechanism::ClassifierRing => "ClassifierRing",
            Mechanism::ContactSides => "ContactSides",
            Mechanism::TangentPinches => "TangentPinches",
            Mechanism::TangentRecordsToContacts => "TangentRecordsToContacts",
            Mechanism::CoincidentGlueBeforeContacts => "CoincidentGlueBeforeContacts",
            Mechanism::ComplexPrimary => "ComplexPrimary",
            Mechanism::AnalyticTorusIntersection => "AnalyticTorusIntersection",
            Mechanism::EditJournalShadow => "EditJournalShadow",
            Mechanism::TopologyPostconditions => "TopologyPostconditions",
            Mechanism::CapBoundaryConformance => "CapBoundaryConformance",
            Mechanism::ExactIsoEdges => "ExactIsoEdges",
            Mechanism::SizeBox => "SizeBox",
            Mechanism::SamePlaces => "SamePlaces",
            Mechanism::SharedAreaEnds => "SharedAreaEnds",
            Mechanism::EdgeLinks => "EdgeLinks",
            Mechanism::TinyEdges => "TinyEdges",
            Mechanism::SliverCures => "SliverCures",
            Mechanism::JoinedCutsOverlap => "JoinedCutsOverlap",
        }
    }

    /// The mechanism named `name` ([`Mechanism::name`]).
    pub fn from_name(name: &str) -> Option<Mechanism> {
        Mechanism::ALL.into_iter().find(|m| m.name() == name)
    }

    fn bit(self) -> u64 {
        1 << (self as u32)
    }
}

static DISABLED: AtomicU64 = AtomicU64::new(0);

/// Whether `mechanism` runs: always, outside a negative control.
pub fn enabled(mechanism: Mechanism) -> bool {
    DISABLED.load(Ordering::Relaxed) & mechanism.bit() == 0
}

/// Run `f` with `mechanisms` turned off, then restore them (also when
/// `f` panics). Controls in one process run one at a time.
#[cfg(any(test, feature = "negative-controls"))]
pub fn with_disabled<R>(mechanisms: &[Mechanism], f: impl FnOnce() -> R) -> R {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    struct Restore(u64);
    impl Drop for Restore {
        fn drop(&mut self) {
            DISABLED.store(self.0, Ordering::Relaxed);
        }
    }
    let _guard = LOCK
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let before = DISABLED.load(Ordering::Relaxed);
    let _restore = Restore(before);
    let bits = mechanisms.iter().fold(before, |acc, m| acc | m.bit());
    DISABLED.store(bits, Ordering::Relaxed);
    f()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_disabled_mechanism_is_restored_after_its_control() {
        assert!(enabled(Mechanism::RecordMeetings));
        let inside = with_disabled(&[Mechanism::RecordMeetings], || {
            (
                enabled(Mechanism::RecordMeetings),
                enabled(Mechanism::ContactSides),
            )
        });
        assert_eq!(inside, (false, true));
        assert!(enabled(Mechanism::RecordMeetings));
    }

    #[test]
    fn every_mechanism_is_found_by_its_name() {
        for m in Mechanism::ALL {
            assert_eq!(Mechanism::from_name(m.name()), Some(m));
        }
        assert_eq!(Mechanism::from_name("NoSuchMechanism"), None);
    }
}
