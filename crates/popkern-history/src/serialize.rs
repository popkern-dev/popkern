//! Serialization and deserialization for the parametric feature tree.
//!
//! The [`FeatureTree`] is the document format: BRep state is NOT saved
//! because it can be deterministically rebuilt by calling
//! [`FeatureTree::replay`] after loading.  Only the structural data
//! (features, timeline, rollback index, operation-id counter) is persisted.
//!
//! # Format
//!
//! Documents are stored as **JSON** (`.pkn` files).  The format is
//! human-readable and git-friendly.  Future versions may offer a compact
//! binary encoding via the `bincode` dev-dependency.
//!
//! # Round-trip
//!
//! ```no_run
//! # use popkern_history::FeatureTree;
//! # use popkern_core::tolerance::Tolerance;
//! let mut tree = FeatureTree::new();
//! // … add features …
//! let bytes = tree.save().expect("save failed");
//! let mut loaded = FeatureTree::load(&bytes).expect("load failed");
//! loaded.replay(Tolerance::default()).expect("replay failed");
//! ```

use serde::{Deserialize, Serialize};

use popkern_core::naming::{NAMING_SCHEME_VERSION, OLDEST_NAMING_SCHEME};

use crate::FeatureTree;
use crate::error::HistoryError;

/// Current document format version: what [`FeatureTree::save`] writes.
///
/// Version history (the compatibility policy is
/// `docs/decisions/2026-08-30-pkn-format-compatibility-policy.md`):
/// - **6** (2026-12-18, PK-1423): the kernel holds metres at a 1e-8 m
///   resolution and a part records its length unit (`length_unit`).
///   A version-5 document holding the numbers its author wrote (the
///   default unit, read as millimetres) opens with every length scaled
///   by 1e-3, and every older document drops its build tolerance for
///   the kernel's (`document_migration`); the report names the change.
/// - **5** (2026-10-03, PK-629): the envelope carries EITHER `tree`
///   (a part document, unchanged) OR `assembly` (part definitions and
///   placed instances, `popkern-assembly`). Bumped so a version-4
///   reader refuses an assembly by version instead of failing on the
///   missing `tree`; part documents differ only in the number.
/// - **4** (2026-08-30): `naming_scheme` envelope field; label table,
///   auto-label counters and build tolerance on the tree; `RawBody`,
///   `Transform`, analytic sketches, draft literal planes, full fillet
///   recipes. Every field defaults, so version-3 documents load.
/// - **3**: the format before the scripted-modeling campaign.
pub const CURRENT_VERSION: u32 = 6;

/// Oldest document format version [`FeatureTree::load`] reads.
pub const MIN_SUPPORTED_VERSION: u32 = 3;

/// The naming scheme every document without a `naming_scheme` field was
/// written under: the field arrived while scheme 1 was the only scheme.
const UNRECORDED_NAMING_SCHEME: u32 = 1;

/// Versioned envelope used for serialization (writing).
///
/// The `tree` field is the full [`FeatureTree`] payload.
#[derive(Serialize)]
struct PknDocumentOut<'a> {
    /// Format version — currently always [`CURRENT_VERSION`].
    version: u32,
    /// Entity-naming scheme the stored references were minted under —
    /// the tree's own scheme when writing.
    naming_scheme: u32,
    /// The feature tree payload.
    tree: &'a FeatureTree,
}

/// Versioned envelope used for deserialization (reading).
#[derive(Deserialize)]
struct PknDocumentIn {
    /// Format version found in the file.
    version: u32,
    /// Naming scheme found in the file ([`UNRECORDED_NAMING_SCHEME`]
    /// when absent).
    #[serde(default = "unrecorded_naming_scheme")]
    naming_scheme: u32,
    /// The feature tree payload; absent in an assembly document.
    #[serde(default)]
    tree: Option<FeatureTree>,
    /// Present (and not read here) in an assembly document.
    #[serde(default)]
    assembly: Option<serde::de::IgnoredAny>,
}

fn unrecorded_naming_scheme() -> u32 {
    UNRECORDED_NAMING_SCHEME
}

/// Check that the file's naming scheme is one this build reads.
///
/// Every scheme since [`OLDEST_NAMING_SCHEME`] is read: a tree keeps
/// the scheme its names were minted under and replays with that
/// scheme's rules (PK-677), so no stored reference is migrated.
fn check_naming_scheme(file_scheme: u32) -> Result<(), HistoryError> {
    if (OLDEST_NAMING_SCHEME..=NAMING_SCHEME_VERSION).contains(&file_scheme) {
        Ok(())
    } else {
        Err(HistoryError::UnsupportedNamingScheme {
            file_scheme,
            supported: NAMING_SCHEME_VERSION,
        })
    }
}

impl FeatureTree {
    /// Serialize the feature tree to bytes (JSON format).
    ///
    /// The output is wrapped in a versioned document envelope at
    /// [`CURRENT_VERSION`].  Session-local state (cache, undo log, current
    /// BRep, body BReps) is **not** serialized.  After loading, call
    /// [`replay`](Self::replay) to rebuild all runtime state.
    ///
    /// # Errors
    ///
    /// Returns [`HistoryError::SerializeError`] if JSON serialization fails.
    pub fn save(&self) -> Result<Vec<u8>, HistoryError> {
        let doc = PknDocumentOut {
            version: CURRENT_VERSION,
            naming_scheme: self.naming_scheme,
            tree: self,
        };
        serde_json::to_vec(&doc).map_err(|e| HistoryError::SerializeError(e.to_string()))
    }

    /// Deserialize a feature tree from bytes.
    ///
    /// Versions [`MIN_SUPPORTED_VERSION`]..=[`CURRENT_VERSION`] are read;
    /// older ones load through their field defaults (the additions
    /// since version 3 all default), and the tree is written back at
    /// [`CURRENT_VERSION`]. Any other version returns
    /// [`HistoryError::UnsupportedVersion`].
    ///
    /// The returned tree has no BRep state — call [`replay`](Self::replay) to
    /// rebuild it.
    ///
    /// # Errors
    ///
    /// - [`HistoryError::SerializeError`] — malformed JSON or structural mismatch.
    /// - [`HistoryError::UnsupportedVersion`] — file was written by a different build.
    /// - [`HistoryError::UnsupportedNamingScheme`] — the file's entity names
    ///   were minted under a scheme this build cannot read.
    /// - [`HistoryError::AssemblyDocument`] — the file is an assembly
    ///   (several part documents), not one tree.
    pub fn load(data: &[u8]) -> Result<Self, HistoryError> {
        let doc: PknDocumentIn = serde_json::from_slice(data)
            .map_err(|e| HistoryError::SerializeError(e.to_string()))?;

        if !(MIN_SUPPORTED_VERSION..=CURRENT_VERSION).contains(&doc.version) {
            return Err(HistoryError::UnsupportedVersion {
                file_version: doc.version,
                min_supported: MIN_SUPPORTED_VERSION,
                max_supported: CURRENT_VERSION,
            });
        }

        check_naming_scheme(doc.naming_scheme)?;

        let mut tree = match (doc.tree, doc.assembly) {
            (Some(tree), _) => tree,
            (None, Some(_)) => return Err(HistoryError::AssemblyDocument),
            (None, None) => {
                return Err(HistoryError::SerializeError(
                    "missing field `tree`".to_string(),
                ));
            }
        };
        // The envelope speaks for a tree written before the tree held
        // its own scheme.
        tree.naming_scheme = tree.naming_scheme.min(doc.naming_scheme);
        let stored = tree.build_tolerance;
        tree.migrate_to_metres(doc.version)?;
        tree.build_tolerance = None;
        if let Some(t) = stored {
            tree.load_warnings
                .push(crate::document::DocumentWarning::ToleranceIgnored { stored: t.linear() });
        }
        tree.rebuild_indices();
        tree.enforce_unique_feature_labels();
        // The body manager is not serialized: every feature node records
        // its body, so the assignments come back from the timeline
        // (PK-710 — a loaded document reported no bodies), with the
        // further bodies a feature serving several bodies wrote (PK-1120).
        let assignments: Vec<_> = tree
            .timeline
            .iter()
            .filter_map(|&id| tree.features.get(id).map(|n| (id, n)))
            .flat_map(|(id, n)| {
                let further = n
                    .output_bodies
                    .iter()
                    .map(|o| o.body)
                    .filter(|&b| b != n.body);
                std::iter::once(n.body).chain(further).map(move |b| (b, id))
            })
            .collect();
        tree.body_manager.rebuild(assignments);
        Ok(tree)
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
#[path = "serialize_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "serialize_roundtrip_tests.rs"]
mod roundtrip_tests;

impl FeatureTree {
    /// Rebuild the `OperationId` -> `FeatureId` index from the features
    /// SlotMap.
    ///
    /// Called after deserialization to restore the transient `op_index`
    /// field.
    pub(crate) fn rebuild_indices(&mut self) {
        self.op_index.clear();
        for (fid, node) in &self.features {
            self.op_index.insert(node.operation_id, fid);
        }
    }
}
