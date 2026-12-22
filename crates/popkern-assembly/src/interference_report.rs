//! What an interference check is asked and what it reports (split
//! from `interference.rs` under the 500-line budget).

use serde::Serialize;

/// What to check.
#[derive(Debug, Clone)]
pub struct InterferenceOptions {
    /// Report pairs whose distance may be below this (0 reports only
    /// touching and interfering pairs).
    pub clearance: f64,
    /// The contact band: distances at or below it are contact, and an
    /// overlap of volume at most its cube is none; `None` takes the
    /// kernel's resolution. A modelling length, not a resolution (FD3).
    pub contact: Option<f64>,
    /// Tessellation chord height as a fraction of each part's size.
    pub chord_fraction: f64,
    /// Check only occurrences whose path is one of these or lies
    /// below one (`"rotor_L"` takes `rotor_L/shaft`); empty checks
    /// every occurrence. A drive-train sweep checks the parts that
    /// move against each other, not the whole machine at every step.
    pub among: Vec<String>,
    /// Build the overlap of interfering pairs to report its volume.
    /// Without it, a pair proven overlapping from its meshes alone
    /// (`mesh_bvh::certain_overlap`) is reported interfering with no
    /// volume — a swing needs the contact, not its size.
    pub overlap_volume: bool,
    /// Report how a touching pair touches (point, curve or area) and an
    /// area contact's area (`interference_contact`): a contact report and
    /// a partition per touching pair, so off by default (measured: the
    /// six-axis arm's whole-assembly check went 18-43 s to 131 s with it
    /// on). Without it a touching pair reports its distance alone.
    pub contact_area: bool,
}

impl Default for InterferenceOptions {
    fn default() -> Self {
        InterferenceOptions {
            clearance: 0.0,
            contact: None,
            chord_fraction: 1e-3,
            among: Vec::new(),
            overlap_volume: true,
            contact_area: false,
        }
    }
}

/// How a pair of occurrences relate.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum PairStatus {
    /// Apart: `distance` (upper bound when `refined`) and a certified
    /// `lower_bound` above the contact tolerance.
    Clear {
        /// The reported distance.
        distance: f64,
        /// Certified lower bound on the true distance.
        lower_bound: f64,
        /// Whether `distance` was refined onto the true faces.
        refined: bool,
    },
    /// In contact (distance within the tolerance), no overlap volume.
    Touching {
        /// The reported distance.
        distance: f64,
        /// How far the touch extends, when asked (`contact_area`) and
        /// the kernel finds the contact at its tolerance.
        contact: Option<crate::interference_contact::ContactExtent>,
        /// The shared face area of an area contact (m²).
        area: Option<f64>,
        /// Why the kernel could not describe the contact.
        decline: Option<String>,
    },
    /// Overlapping solids.
    Interfering {
        /// Volume of the overlap, when the boolean built it.
        volume: Option<f64>,
        /// Why the boolean declined, when it did.
        decline: Option<String>,
    },
}

/// One reported pair.
#[derive(Debug, Clone, Serialize)]
pub struct PairReport {
    /// First occurrence path.
    pub a: String,
    /// Second occurrence path.
    pub b: String,
    /// The relation.
    #[serde(flatten)]
    pub status: PairStatus,
    /// The closest points (world), when apart or touching.
    pub closest: Option<[[f64; 3]; 2]>,
    /// The faces those points lie on, as entity paths.
    pub faces: Option<[String; 2]>,
}

/// Every reported pair, worst first (interfering, touching, then by
/// distance).
#[derive(Debug, Clone, Serialize)]
pub struct InterferenceReport {
    /// The pairs within the clearance.
    pub pairs: Vec<PairReport>,
    /// Part occurrences checked.
    pub occurrences: usize,
    /// Pairs whose bounds came within the clearance (each measured).
    pub candidate_pairs: usize,
    /// The contact band used.
    pub contact: f64,
    /// The clearance asked for.
    pub clearance: f64,
}

impl InterferenceReport {
    /// The report read in a unit `metres_per_unit` metres long: lengths
    /// divided by it, areas by its square, volumes by its cube. The
    /// kernel reports SI; a script reads its own unit.
    pub fn in_unit(mut self, metres_per_unit: f64) -> InterferenceReport {
        let k = metres_per_unit;
        for pair in &mut self.pairs {
            match &mut pair.status {
                PairStatus::Clear {
                    distance,
                    lower_bound,
                    ..
                } => {
                    *distance /= k;
                    *lower_bound /= k;
                }
                PairStatus::Touching { distance, area, .. } => {
                    *distance /= k;
                    if let Some(a) = area {
                        *a /= k * k;
                    }
                }
                PairStatus::Interfering { volume, .. } => {
                    if let Some(v) = volume {
                        *v /= k * k * k;
                    }
                }
            }
            if let Some(points) = &mut pair.closest {
                for p in points.iter_mut() {
                    for c in p.iter_mut() {
                        *c /= k;
                    }
                }
            }
        }
        self.contact /= k;
        self.clearance /= k;
        self
    }
}
