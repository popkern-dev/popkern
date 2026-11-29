use super::super::{ChartCell, RingRun, cell_windows};
use popkern_core::geometry::Point3;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::topology::HalfEdgeHandle;
use std::f64::consts::TAU;

/// A torus face's cell bounded by one curved pcurve, a unit circle in
/// the chart round (3, 3), chorded in 32 steps as `face_chart_cell`
/// samples it: each chord sags up to 1 − cos(π/32) ≈ 4.8e-3 off it.
fn circle_cell() -> ChartCell {
    let pcurve = Pcurve::elliptical((3.0, 3.0), 1.0, 1.0, 0.0, 0.0, TAU, 0.0, 1.0);
    let samples = (0..=32)
        .map(|i| {
            let p = pcurve.point_at(i as f64 / 32.0);
            (p.x, p.y)
        })
        .collect();
    ChartCell {
        ring: vec![RingRun {
            he: HalfEdgeHandle::default(),
            t0: 0.0,
            t1: 1.0,
            samples,
            pcurve,
        }],
        u_range: (2.0, 4.0),
        v_range: (2.0, 4.0),
        u_period: Some(TAU),
        v_period: Some(TAU),
        closes: true,
        counter_clockwise: true,
        band: 1e-9,
    }
}

fn line(a: (f64, f64), b: (f64, f64)) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(a.0, a.1, 0.0), Point3::new(b.0, b.1, 0.0)],
        weights: vec![1.0, 1.0],
    }
}

/// Distance of a window end from the boundary circle itself.
fn off_circle(curve: &NurbsCurve, t: f64) -> f64 {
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
