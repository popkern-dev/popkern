//! A closed chart's seam is no edge of a face spanning its period.

use super::into_window;

#[test]
fn a_hit_past_a_closed_seam_reads_a_period_over() {
    assert!((into_window(-0.0131, Some(1.0), (0.0, 1.0)) - 0.9869).abs() < 1e-12);
    assert!((into_window(1.02, Some(1.0), (0.0, 1.0)) - 0.02).abs() < 1e-12);
    assert_eq!(into_window(0.4, Some(1.0), (0.0, 1.0)), 0.4);
    // Not closed, or the face covering part of the period: unchanged.
    assert_eq!(into_window(-0.0131, None, (0.0, 1.0)), -0.0131);
}
