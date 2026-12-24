//! A branch stands for its own span and no more, whichever way the
//! pcurve is stored and run.

use super::*;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};

const RADIUS: f64 = 30.0;

/// A circle on a plane in four rational quarters, stored from its start
/// or from its end.
fn circle(backwards: bool, reversed: bool) -> SeamSideSource {
    let w = std::f64::consts::SQRT_2 / 2.0;
    let ring = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let mut pcurve = Pcurve::from_nurbs(NurbsCurve {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        control_points: ring
            .iter()
            .map(|&(x, y)| Point3::new(RADIUS * x, RADIUS * y, 0.0))
            .collect(),
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    });
    if backwards {
        std::mem::swap(&mut pcurve.t_start, &mut pcurve.t_end);
    }
    let plane = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    SeamSideSource::new(&plane, &pcurve, reversed).unwrap_or_else(|e| panic!("{e}"))
}

/// How far from the circle a state's position may lie.
fn off_circle(state: &SideState) -> f64 {
    let p = state.p.value();
    let r = (p.x.sqr() + p.y.sqr()).sqrt();
    (r - Interval::point(RADIUS)).mag()
}

#[test]
fn pieces_stand_for_their_own_spans() {
    for (backwards, reversed) in [(false, false), (false, true), (true, false), (true, true)] {
        let mut side = circle(backwards, reversed);
        // One quarter: its neighbours are met at a knot only.
        let quarter = Interval::spanning(0.25, 0.5);
        let pieces = side
            .state_pieces(quarter)
            .unwrap_or_else(|e| panic!("backwards {backwards}, reversed {reversed}: {e}"));
        assert_eq!(pieces.len(), 3);
        let whole = pieces
            .iter()
            .filter(|(_, part, _)| *part == quarter)
            .count();
        assert_eq!(whole, 1, "one span is the quarter's own");
        for (_, part, state) in &pieces {
            if *part != quarter {
                assert!(part.width() < 1e-12, "{part:?}");
                assert!(off_circle(state) < 1e-9, "{:e}", off_circle(state));
            }
        }
        // Run on over the quarter, the neighbours leave the circle.
        let astray = side
            .state_branches(Interval::spanning(0.375, 0.5))
            .unwrap_or_else(|e| panic!("{e}"))
            .iter()
            .map(|(_, state)| off_circle(state))
            .fold(0.0_f64, f64::max);
        assert!(astray > 1.0, "{astray:e}");
        // An interval over a knot is shared out between its two spans.
        let over = Interval::spanning(0.4, 0.6);
        let widths: f64 = side
            .state_pieces(over)
            .unwrap_or_else(|e| panic!("{e}"))
            .iter()
            .map(|(_, part, _)| part.width())
            .sum();
        assert!((widths - over.width()).abs() < 1e-12);
    }
}

#[test]
fn a_gap_between_the_parts_is_seen() {
    let s = Interval::spanning(0.2, 0.8);
    let part = Interval::spanning;
    assert!(cover(&mut [part(0.5, 0.9), part(0.1, 0.5)], s));
    assert!(!cover(&mut [part(0.1, 0.4), part(0.5, 0.9)], s));
    assert!(!cover(&mut [part(0.3, 0.9)], s));
    assert!(!cover(&mut [part(0.2, 0.7)], s));
    assert!(!cover(&mut [], s));
}
