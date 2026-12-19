//! Assemblies saved before the kernel held metres (format version 5)
//! open in metres (FD3 S3; the user's decision, 2026-12-18: migrate on
//! load). An assembly had no unit then: its placements, mate places,
//! distances and length parameters hold the numbers its script wrote,
//! millimetres by convention. Each is scaled by 1e-3 here, the assembly
//! is given the millimetre unit, and each part tree is migrated by its
//! own rule (`popkern_history::document_migration`).

use popkern_core::geometry::transform::Transform3;
use popkern_history::document_migration::{
    LAST_RAW_LENGTH_VERSION, RAW_TO_METRES, dimension_scale,
};
use popkern_history::unit::Unit;

use crate::assembly::Instance;
use crate::error::AssemblyError;
use crate::mates::{Mate, MateEntity, MateKind};
use crate::params::AssemblyParam;
use crate::placement::Placement;

/// Whether an assembly saved at `version` holds raw lengths.
pub(crate) fn holds_raw_lengths(version: u32) -> bool {
    version <= LAST_RAW_LENGTH_VERSION
}

/// An instance's placement with its translation scaled by `k`.
pub(crate) fn rescale_instance(instance: &mut Instance, k: f64) -> Result<(), AssemblyError> {
    let mut matrix = instance.placement.transform().matrix;
    for row in matrix.iter_mut().take(3) {
        row[3] *= k;
    }
    instance.placement = Placement::from_matrix(Transform3 { matrix }, &instance.name)?;
    Ok(())
}

/// Length parameters scaled by their dimension; a metre-tagged one
/// retagged millimetres (what its numbers were), its display bounds
/// kept, any other's scaled with its display value.
pub(crate) fn rescale_params(params: &mut [AssemblyParam], k: f64) {
    for p in params {
        let s = dimension_scale(p.unit.kind(), k);
        p.value *= s;
        if p.unit == Unit::Meters {
            p.unit = Unit::Millimeters;
        } else if let Some([lo, hi]) = p.bounds.as_mut() {
            *lo *= s;
            *hi *= s;
        }
    }
}

/// Mate places and distances scaled by `k`; a distance drive's offset
/// with them and its scale by what its parameter's own scale leaves
/// (`distance = offset + scale × p` holds in the new lengths).
pub(crate) fn rescale_mates(mates: &mut [Mate], params: &[AssemblyParam], k: f64) {
    for mate in mates {
        for side in [&mut mate.a, &mut mate.b] {
            match &mut side.entity {
                MateEntity::Axis { origin, .. } | MateEntity::Plane { origin, .. } => {
                    origin.iter_mut().for_each(|c| *c *= k);
                }
                MateEntity::Face { .. } | MateEntity::Datum { .. } => {}
            }
        }
        let is_distance = match &mut mate.kind {
            MateKind::Distance { distance, .. } | MateKind::AxialOffset { distance } => {
                *distance *= k;
                true
            }
            _ => false,
        };
        if let (true, Some(drive)) = (is_distance, mate.drive.as_mut()) {
            let param_scale = params
                .iter()
                .find(|p| p.name == drive.param)
                .map_or(1.0, |p| dimension_scale(p.unit.kind(), k));
            drive.offset *= k;
            drive.scale *= k / param_scale;
        }
    }
}

/// Metres per raw length unit.
pub(crate) const RAW_SCALE: f64 = RAW_TO_METRES;
