use super::super::cell_windows;
use super::super::chart_cell_crossings::tests::{circle_cell, line, off_circle};

/// A record cutting off a sliver of the cell far shorter than the clip's
/// sampling interval keeps its window wherever the samples fall: read at
/// the samples alone, it was found in one phase of five.
#[test]
fn a_cut_shorter_than_the_sampling_interval_is_found() {
    let cell = circle_cell();
    // A cut 1e-5 deep at the circle's top, 8.9e-3 long; samples 0.052 apart.
    for phase in 0..16 {
        let x = 0.4 + 5.0 / 96.0 * f64::from(phase) / 16.0;
        let record = line((x, 4.0 - 1.0e-5), (x + 5.0, 4.0 - 1.0e-5));
        let windows = cell_windows(&cell, &record);
        assert_eq!(windows.len(), 1, "phase {phase}: {windows:?}");
        let (enter, exit) = windows[0];
        assert!((5.0 * (exit - enter) - 8.94e-3).abs() < 1.0e-4);
        for t in [enter, exit] {
            assert!(off_circle(&record, t) < 1.0e-9, "phase {phase}");
        }
    }
}

/// A record passing outside the boundary by less than a chord's sag has no
/// window.
#[test]
fn a_record_passing_clear_has_none() {
    let record = line((0.4, 4.0 + 1.0e-5), (5.4, 4.0 + 1.0e-5));
    assert!(cell_windows(&circle_cell(), &record).is_empty());
}
