//! A served body's volume, as every judge reads it.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

/// The body's volume (an empty body's is zero), `None` where the measure
/// declines.
pub(super) fn volume(body: &BRep, _tol: &Tolerance) -> Option<f64> {
    if body.faces.is_empty() {
        return Some(0.0);
    }
    super::cost::step("judge volume", || popkern_measure::body_volume(body).ok())
}

/// Why a served body's volume could not be measured: the measure's own
/// error, so a tier line names the failing face or stage.
pub(super) fn volume_failure(body: &BRep, _tol: &Tolerance) -> String {
    match popkern_measure::body_volume(body) {
        Err(e) => format!("volume failed: {e}"),
        Ok(_) => "volume failed".into(),
    }
}
