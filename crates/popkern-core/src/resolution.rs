//! The kernel's one resolution (FD3, docs/architecture/fixed-resolution.md).
//!
//! As in Parasolid, the kernel holds one linear resolution and one length
//! unit: no body, document or operation chooses another. Two things within
//! the resolution are one place; sloppy data is carried only by the
//! tolerances stamped on the edges and vertices that need them (the
//! tolerance contract, PK-1382), and fitting or approximation tolerances
//! are explicit per operation. [`crate::tolerance::Tolerance::default`]
//! is this resolution with the quantities derived from it.
//!
//! The migration keeps today's value until every length decision reads
//! the resolution, then moves the kernel to the metre and the resolution
//! to 1e-8 m in one step, with documents converting their units at the
//! boundary (docs/architecture/fixed-resolution.md, stage S3).
//!
//! **Scale covariance.** A decision that reads every length it compares
//! from the resolution gives the same answer when the whole scene and the
//! resolution are scaled by one factor. A power of two scales every f64
//! exactly, so under [`with_scale`] (test builds and the
//! `negative-controls` feature only, never public behaviour) any decision
//! that changes is a length constant not read from the resolution: the
//! probe that finds them (stage S2).

use std::sync::atomic::{AtomicI32, Ordering};

/// The linear resolution, in kernel length units, at scale 1: two points
/// this close are one place. Read it through [`linear`].
pub const LINEAR: f64 = 1e-8;

/// Half the size box, in kernel units: every coordinate of a body lies
/// within +-500 m of the origin (Parasolid's box is 1 km across). Its
/// roundoff sets how far over the resolution a distance between two
/// coordinates may read ([`crate::tolerance::Tolerance::within_linear`]).
pub const SIZE_BOX_HALF: f64 = 500.0;

/// Half the size box as a check reads it: [`SIZE_BOX_HALF`], scaled with
/// the resolution inside a scale probe (the box is a number of
/// resolutions, what a double can hold).
pub fn size_box_half() -> f64 {
    SIZE_BOX_HALF * (linear() / LINEAR)
}

/// The resolution the kernel's numeric constants were tuned at, before
/// the kernel had one: every constant with the dimension of a length to
/// the power d is that value times [`tuned_scale`]`^d`, so it keeps its
/// tuned ratio to the resolution at any scale (the probe's, and the
/// metre kernel's after the flip).
pub const TUNED_AT: f64 = 1e-6;

/// The resolution over [`TUNED_AT`]: 1 today, the probe's power of two
/// inside a scale probe, 1e-2 once the kernel is in metres at 1e-8.
pub fn tuned_scale() -> f64 {
    linear() / TUNED_AT
}

/// A length expressed in `surface`'s chart units, for a uv accuracy taken
/// from a length (a conversion tolerance, a uv band): as it is where a
/// chart parameter is a length (a plane's u and v, a cylinder's or
/// cone's v), else divided by [`tuned_scale`], so a dimensionless chart
/// (angles, knot values) keeps the uv accuracy it was tuned at whatever
/// the scale. A mixed chart takes the length, the finer of the two
/// at scales under the tuned one. At the tuned resolution, `length`.
pub fn in_chart_units(length: f64, surface: &crate::geometry::surface::SurfaceGeometry) -> f64 {
    let (u, v) = surface.parameters_are_lengths();
    if u || v {
        length
    } else {
        length / tuned_scale()
    }
}

/// `v` normalized as `Vec3::normalized` does, declining under
/// `f64::EPSILON` times the tuned scale to `dimension` (the power of a
/// length `v`'s magnitude has: 2 for a chart normal, 4 for two chart
/// normals crossed) rather than the absolute `f64::EPSILON`: the same
/// result as `normalized` at the tuned resolution, and the same verdict
/// on a part scaled with the resolution.
pub fn normalized_at(v: crate::geometry::Vec3, dimension: i32) -> Option<crate::geometry::Vec3> {
    let len = v.length();
    if len < f64::EPSILON * tuned_scale().powi(dimension) || !len.is_finite() {
        None
    } else {
        Some(crate::geometry::Vec3::new(v.x / len, v.y / len, v.z / len))
    }
}

/// The probe's power-of-two exponent; zero outside a scale probe.
static SCALE_EXPONENT: AtomicI32 = AtomicI32::new(0);

/// The linear resolution: [`LINEAR`], times the probe's power of two
/// inside a scale probe.
pub fn linear() -> f64 {
    match SCALE_EXPONENT.load(Ordering::Relaxed) {
        0 => LINEAR,
        k => LINEAR * 2f64.powi(k),
    }
}

/// Run `f` with the resolution scaled by `2^exponent`, then restore it
/// (also when `f` panics). Probes in one process run one at a time; the
/// scale is process-wide, so work `f` hands to other threads sees it.
#[cfg(any(test, feature = "negative-controls"))]
pub fn with_scale<R>(exponent: i32, f: impl FnOnce() -> R) -> R {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    struct Restore(i32);
    impl Drop for Restore {
        fn drop(&mut self) {
            SCALE_EXPONENT.store(self.0, Ordering::Relaxed);
        }
    }
    let _guard = LOCK
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let _restore = Restore(SCALE_EXPONENT.load(Ordering::Relaxed));
    SCALE_EXPONENT.store(exponent, Ordering::Relaxed);
    f()
}

/// Run `f` at the unscaled resolution inside a scale probe (no lock: a
/// probe holds it), then restore the probe's scale: a probe builds its
/// inputs as an unscaled run does, scales them exactly, and runs the
/// operation under the scaled resolution.
#[cfg(any(test, feature = "negative-controls"))]
pub fn unscaled<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(i32);
    impl Drop for Restore {
        fn drop(&mut self) {
            SCALE_EXPONENT.store(self.0, Ordering::Relaxed);
        }
    }
    let _restore = Restore(SCALE_EXPONENT.swap(0, Ordering::Relaxed));
    f()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_scale_probe_scales_the_resolution_exactly_and_restores_it() {
        assert_eq!(linear(), LINEAR);
        let inside = with_scale(-10, linear);
        assert_eq!(inside, LINEAR / 1024.0);
        assert_eq!(crate::tolerance::Tolerance::default().linear(), LINEAR);
        let tol = with_scale(-10, crate::tolerance::Tolerance::default);
        assert_eq!(tol.linear(), LINEAR / 1024.0);
        assert_eq!(linear(), LINEAR);
        let nested = with_scale(-10, || (unscaled(linear), linear()));
        assert_eq!(nested, (LINEAR, LINEAR / 1024.0));
    }
}
