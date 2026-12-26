use super::super::{ChartCell, RingRun, cell_windows};
use popkern_core::geometry::Point3;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::topology::HalfEdgeHandle;
use std::f64::consts::TAU;

/// A torus face's cell bounded by one curved pcurve, a unit circle in
/// the chart round (3, 3), chorded in 32 steps as `face_chart_cell`
/// samples it: each chord sags up to 1 − cos(π/32) ≈ 4.8e-3 off it.
pub(in super::super) fn circle_cell() -> ChartCell {
    let pcurve = Pcurve::elliptical((3.0, 3.0), 1.0, 1.0, 0.0, 0.0, TAU, 0.0, 1.0);
    let samples: Vec<(f64, f64)> = (0..=32)
        .map(|i| {
            let p = pcurve.point_at(i as f64 / 32.0);
            (p.x, p.y)
        })
        .collect();
    let sags = super::super::chart_cell_lens::chord_sags(&samples, &pcurve, 0.0, 1.0);
    let max_sag = sags.iter().copied().fold(0.0, f64::max);
    ChartCell {
        ring: vec![RingRun {
            he: HalfEdgeHandle::default(),
            t0: 0.0,
            t1: 1.0,
            samples,
            pcurve,
            sags,
        }],
        holes: Vec::new(),
        u_range: (2.0, 4.0),
        v_range: (2.0, 4.0),
        u_period: Some(TAU),
        v_period: Some(TAU),
        pad_floor: 1e-9,
        closes: true,
        counter_clockwise: true,
        band: 1e-9,
        max_sag,
    }
}

pub(in super::super) fn line(a: (f64, f64), b: (f64, f64)) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)],
        weights: vec![1.0, 1.0],
    }
}

/// Distance of a window end from the boundary circle itself.
pub(in super::super) fn off_circle(curve: &NurbsCurve, t: f64) -> f64 {
    use popkern_core::geometry::curve::CurveEval as _;
    let p = curve.point_at(t);
    ((p.x - 3.0).hypot(p.y - 3.0) - 1.0).abs()
}

/// A record crossing a curved boundary between its ring samples has its
/// window ends on the boundary pcurve, not on the chords: the chord
/// crossings stood 2e-3 inside the circle (scene 546: a torus edge
/// chorded in 32 steps sagged 0.04 in space and the record's piece
/// overshot the edge's vertex, its end dangling). Fails without
/// `polish_crossing` (a window end 4.7e-3 off the circle).
#[test]
fn a_window_end_lies_on_the_boundary_pcurve_not_its_chord() {
    let cell = circle_cell();
    for (a, b) in [
        ((1.5, 3.05), (4.5, 3.42)),
        ((3.11, 1.4), (2.87, 4.6)),
        ((1.7, 1.9), (4.3, 3.8)),
    ] {
        let curve = line(a, b);
        let windows = cell_windows(&cell, &curve);
        assert_eq!(windows.len(), 1, "one window across the disc: {windows:?}");
        let (enter, exit) = windows[0];
        for t in [enter, exit] {
            let d = off_circle(&curve, t);
            assert!(d < 1e-9, "window end {t} stands {d:.3e} off the boundary");
        }
    }
}

/// A record grazing the boundary along a chord's sag (inside the
/// circle's chord band, never reaching the circle) keeps the chord
/// verdict: the polish has no crossing to converge on and must not
/// invent one off the bracket.
#[test]
fn a_crossing_with_no_root_on_the_pcurve_keeps_the_chord_crossing() {
    let cell = circle_cell();
    // A chord between samples 0 and 1 runs from angle 0 to π/16; a
    // vertical line just outside the circle's rightmost point at x = 4
    // but inside the chord's hull meets the chords and not the circle.
    let x = 0.5 * (1.0 + (TAU / 32.0).cos()) + 3.0;
    let curve = line((x - 1e-9, 2.0), (x - 1e-9, 4.0));
    let windows = cell_windows(&cell, &curve);
    for (enter, exit) in windows {
        assert!(enter <= exit);
        for t in [enter, exit] {
            assert!((0.0..=1.0).contains(&t));
        }
    }
}

/// A point between a chord and its arc is on the face: containment
/// reads the pcurve within a chord's sag, not the chord polygon.
#[test]
fn a_point_between_a_chord_and_its_arc_is_inside() {
    let cell = circle_cell();
    let at = |r: f64, angle: f64| (3.0 + r * angle.cos(), 3.0 + r * angle.sin());
    // Chord 0 spans angles 0 to π/16; its midpoint stands at radius
    // cos(π/32) ≈ 0.99518.
    let mid = TAU / 64.0;
    let (u, v) = at(0.999, mid);
    assert!(cell.contains(u, v), "in the lens");
    let (u, v) = at(0.99, mid);
    assert!(cell.contains(u, v), "inside the chord");
    let (u, v) = at(1.001, mid);
    assert!(!cell.contains(u, v), "past the arc");
}

/// A record passing through one chord's lens, inside the circle only
/// between two crossings both within that chord's sag, has a window
/// there: read against the chords it never entered (scene 557: a record
/// dipping 9 across a torus edge whose chords sagged about 10 kept one
/// window across the dip). Fails without the lens parity (no window).
#[test]
fn a_record_through_a_chords_lens_has_its_window_on_the_arc() {
    let cell = circle_cell();
    let mid = TAU / 64.0;
    // Square to the chord's midpoint radius, at radius 0.999: inside the
    // circle over ±0.0447, within the chord's half-length 0.098.
    let (c, s) = (mid.cos(), mid.sin());
    let foot = (3.0 + 0.999 * c, 3.0 + 0.999 * s);
    let curve = line(
        (foot.0 + 0.2 * s, foot.1 - 0.2 * c),
        (foot.0 - 0.2 * s, foot.1 + 0.2 * c),
    );
    let windows = cell_windows(&cell, &curve);
    assert_eq!(windows.len(), 1, "one window through the lens: {windows:?}");
    for t in [windows[0].0, windows[0].1] {
        let d = off_circle(&curve, t);
        assert!(d < 1e-9, "window end {t} stands {d:.3e} off the boundary");
    }
}

/// The circle cell with a hole: a circle of radius 0.3 round its centre,
/// run clockwise as a hole loop runs against its face's outer loop.
fn holed_circle_cell() -> ChartCell {
    let mut cell = circle_cell();
    let pcurve = Pcurve::elliptical((3.0, 3.0), 0.3, 0.3, 0.0, 0.0, TAU, 0.0, 1.0);
    let samples: Vec<(f64, f64)> = (0..=32)
        .map(|i| {
            let p = pcurve.point_at(1.0 - i as f64 / 32.0);
            (p.x, p.y)
        })
        .collect();
    let sags = super::super::chart_cell_lens::chord_sags(&samples, &pcurve, 1.0, 0.0);
    cell.holes.push(vec![RingRun {
        he: HalfEdgeHandle::default(),
        t0: 1.0,
        t1: 0.0,
        samples,
        pcurve,
        sags,
    }]);
    cell
}

/// A face's hole is not on the face: a record across the disc through
/// its hole has a window either side of the hole, each ending on the
/// hole's rim (scene 557: a torus face capped by a plane in a hole kept
/// one window across the hole, and the walk met an orbit of the record
/// alone). Fails without the hole rings (one window).
#[test]
fn a_record_across_a_hole_has_a_window_either_side_of_it() {
    let cell = holed_circle_cell();
    assert!(!cell.contains(3.0, 3.0), "the hole's centre");
    assert!(cell.contains(3.0, 3.6), "between the rims");
    let curve = line((1.5, 3.05), (4.5, 3.12));
    let windows = cell_windows(&cell, &curve);
    assert_eq!(
        windows.len(),
        2,
        "a window either side of the hole: {windows:?}"
    );
    let off_hole = |t: f64| {
        use popkern_core::geometry::curve::CurveEval as _;
        let p = curve.point_at(t);
        ((p.x - 3.0).hypot(p.y - 3.0) - 0.3).abs()
    };
    for t in [windows[0].1, windows[1].0] {
        assert!(
            off_hole(t) < 1e-9,
            "a hole-side end {t} stands {:.3e} off the rim",
            off_hole(t)
        );
    }
}
