//! Documents saved before the kernel held metres (format version 5 and
//! earlier) open in metres (FD3 S3, docs/architecture/fixed-resolution.md;
//! the user's decision, 2026-12-18: migrate on load).
//!
//! A version-5 document made in the default unit stored its lengths as
//! the numbers its author wrote, read as millimetres by convention, with
//! the kernel's 1e-6 as its build tolerance; one authored in millimetres,
//! centimetres or inches stored true SI under a tolerance scaled to its
//! unit (1e-9 to 2.54e-8). The first holds *raw* lengths: every length is
//! scaled by 1e-3 on load (parameters by their dimension, literal geometry
//! in each feature, `document_migration_features`), a metre-tagged length
//! parameter is retagged millimetres (what its numbers meant), and the
//! build tolerance gives way to the kernel's. The second already holds
//! metres and only drops its build tolerance.

use crate::FeatureTree;
use crate::error::HistoryError;
use crate::parameter::ParameterTable;
use crate::unit::{DimensionKind, Unit};

/// The format version whose documents may hold raw lengths: every
/// version before the one that records its length unit.
pub const LAST_RAW_LENGTH_VERSION: u32 = 5;

/// Metres per raw length unit (a raw document's numbers are millimetres).
pub const RAW_TO_METRES: f64 = 1e-3;

/// A build tolerance at or above this read the document's numbers as its
/// lengths (the default 1e-6, or a coarser one); one below was scaled to a
/// true-SI unit (millimetres 1e-9, inches 2.54e-8).
const RAW_TOLERANCE_FLOOR: f64 = 5e-8;

/// How a document's stored lengths were brought into metres on load.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct LengthMigration {
    /// The format version the document was saved at.
    pub from_version: u32,
    /// The factor every stored length was multiplied by (1e-3: the
    /// document's numbers were millimetres).
    pub length_scale: f64,
}

/// How a quantity of `kind` rescales when lengths rescale by `k`.
pub fn dimension_scale(kind: DimensionKind, k: f64) -> f64 {
    match kind {
        DimensionKind::Length => k,
        DimensionKind::InverseLength => 1.0 / k,
        DimensionKind::Area => k * k,
        DimensionKind::Volume => k * k * k,
        DimensionKind::MomentOfArea => k * k * k * k,
        DimensionKind::Angle | DimensionKind::Dimensionless => 1.0,
    }
}

impl FeatureTree {
    /// Bring a document of format `version` into metres. Returns whether
    /// its lengths were raw and rescaled.
    ///
    /// # Errors
    ///
    /// [`HistoryError::SerializeError`] when a feature cannot be migrated
    /// (a constraint sketch whose dimensions expressions drive).
    pub(crate) fn migrate_to_metres(&mut self, version: u32) -> Result<bool, HistoryError> {
        if version > LAST_RAW_LENGTH_VERSION {
            return Ok(false);
        }
        let raw = self
            .build_tolerance
            .is_none_or(|t| t.linear() >= RAW_TOLERANCE_FLOOR);
        // The kernel's resolution is the document's now whatever it held.
        self.build_tolerance = None;
        if !raw {
            return Ok(false);
        }
        let k = RAW_TO_METRES;
        rescale_parameters(&mut self.parameter_table, k);
        let table = &self.parameter_table;
        let scale_of = |id| {
            table
                .get(id)
                .map_or(1.0, |p| dimension_scale(p.unit.kind(), k))
        };
        for config in self.configs.values_mut() {
            for (id, value) in config.overrides.iter_mut() {
                if let crate::config::ParamOverride::Literal(v) = value {
                    *v *= scale_of(*id);
                }
            }
        }
        let scales: Vec<_> = table
            .all_params()
            .map(|(id, p)| (id, dimension_scale(p.unit.kind(), k)))
            .collect();
        for node in self.features.values_mut() {
            crate::document_migration_features::rescale_feature(&mut node.feature, k, &scales)?;
        }
        self.length_unit = Some(Unit::Millimeters);
        self.last_report.length_migration = Some(LengthMigration {
            from_version: version,
            length_scale: k,
        });
        Ok(true)
    }
}

/// Every parameter's value and bounds rescaled by its dimension; a
/// metre-tagged length retagged millimetres (its numbers were).
fn rescale_parameters(table: &mut ParameterTable, k: f64) {
    let ids: Vec<_> = table.all_params().map(|(id, _)| id).collect();
    for id in ids {
        let Some(p) = table.get_mut(id) else {
            continue;
        };
        let s = dimension_scale(p.unit.kind(), k);
        p.value *= s;
        if let Some(last) = p.last_known.as_mut() {
            *last *= s;
        }
        if let Some((lo, hi)) = p.bounds.as_mut() {
            *lo *= s;
            *hi *= s;
        }
        if p.unit == Unit::Meters {
            p.unit = Unit::Millimeters;
        }
    }
}
