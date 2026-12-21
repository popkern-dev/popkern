//! Outward offset of the wavy plate up to its reported max-safe
//! distance (PK-883): every edge's pcurve images trace their edge.
//!
//! The offset measured 1.1e-3..1.9e-3 off at EVERY distance, not just
//! near the fold the max-safe report is bounded by: nine-station rail
//! polylines, a corner-sphere chart pole on the top-corner caps, and —
//! past half the vanish distance — rails, corner vertices and the
//! rolling-ball radius read by closest-point projection onto the offset
//! surface, which lands on the wrong point once the spine lies beyond
//! the offset surface's focal point. Rails, corners and the join
//! classifier now take the original face's normal-field image.

use popkern_core::geometry::transform::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_shell::{ShellDirection, ShellOptions, max_safe_offset, offset::offset_solid};

/// The wavy plate at `k` times its size.
fn wavy_plate(k: f64, tol: Tolerance) -> BRep {
    popkern_examples::offset_corpus::wavy_plate(tol)
        .expect("wavy plate")
        .brep
        .transform(&Transform3::scale_uniform(k))
        .expect("scaled")
}

/// A plate a hundredth the size folds at a hundredth the distance. The
/// free-form fold bound read the chart's speed-scaled normal as a unit
/// one, and the plate at a hundredth folded at 99 for 0.99 (FD3 S3).
#[test]
fn the_wavy_plates_fold_distance_scales_with_it() {
    let tol = Tolerance::default();
    let fold = |k: f64| {
        max_safe_offset(&wavy_plate(k, tol), ShellDirection::Outward, tol)
            .expect("max-safe report")
            .max_distance
    };
    let (whole, small) = (fold(1.0), fold(0.01));
    assert!(
        (small / whole - 0.01).abs() < 1e-6,
        "{small} at a hundredth for {whole}"
    );
}

/// At a centimetre, the plate's size against the resolution as written:
/// at a metre the offsets fit a hundredfold finer and take minutes each
/// (PK-1452).
#[test]
fn the_wavy_plate_offsets_honestly_up_to_its_max_safe_distance() {
    let tol = Tolerance::default();
    let fixture = wavy_plate(0.01, tol);
    let max = max_safe_offset(&fixture, ShellDirection::Outward, tol)
        .expect("max-safe report")
        .max_distance;
    for fraction in [0.2, 0.5, 0.8, 0.9, 1.0] {
        let d = max * fraction;
        let body = offset_solid(&fixture, d, &ShellOptions::default(), tol)
            .unwrap_or_else(|e| panic!("offset {d}: {e}"))
            .brep;
        let worst = body
            .half_edges
            .keys()
            .filter_map(|he| body.measure_half_edge_pcurve_deviation(he))
            .map(|m| m.max_deviation)
            .fold(0.0_f64, f64::max);
        assert!(
            worst <= tol.linear(),
            "offset {d}: worst pcurve image {worst:.3e}"
        );
        let errors = body.validate();
        assert!(errors.is_ok(), "offset {d}: {errors:?}");
    }
}
