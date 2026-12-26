//! How finely a loop's pcurves are read.

use super::{Refine, UvPoint, query_refined_stations};
use crate::geometry::pcurve::Pcurve;
use crate::geometry::{NurbsCurve, Point3};
use crate::validation::winding_honesty::samples::sample_fractions;

/// The most a pcurve's u changes from one of `stations` to the next.
fn longest_step(pcurve: &Pcurve, stations: &[f64]) -> f64 {
    stations
        .windows(2)
        .map(|w| (pcurve.point_at(w[1]).x - pcurve.point_at(w[0]).x).abs())
        .fold(0.0, f64::max)
}

/// A boundary passing beside a pole sweeps half a turn in a hundredth of
/// its length. Read in steps the short way round is the way it went.
/// Recorded failing state: both readings stepped half a period, and the
/// face was read as everything outside its trim (BB-V 26243).
#[test]
fn a_sweep_beside_a_pole_is_read_in_short_steps() {
    let at = |t: f64| Point3::new(0.6 - 0.3 * (200.0 * (t - 0.61)).tanh(), 0.93, 0.0);
    let n = 400_u32;
    let pcurve = Pcurve::from_nurbs(NurbsCurve {
        degree: 1,
        knots: std::iter::once(0.0)
            .chain((0..=n).map(|i| f64::from(i) / f64::from(n)))
            .chain(std::iter::once(1.0))
            .collect(),
        control_points: (0..=n).map(|i| at(f64::from(i) / f64::from(n))).collect(),
        weights: vec![1.0; n as usize + 1],
    });
    let periods = (Some(1.0), None);
    let query = UvPoint { u: 0.5, v: 0.1 };
    let refine = Refine {
        band: 1.0e-7,
        reach: 2.0,
    };
    let read = query_refined_stations(&pcurve, 6, query, refine, periods);
    assert!(longest_step(&pcurve, &read) <= 0.25, "{read:?}");

    // One polynomial piece, its knots saying nothing of the sweep.
    let bezier = |x: [f64; 6]| {
        Pcurve::from_nurbs(NurbsCurve {
            degree: 5,
            knots: [[0.0; 6], [1.0; 6]].concat(),
            control_points: x.map(|x| Point3::new(x, 0.93, 0.0)).to_vec(),
            weights: vec![1.0; 6],
        })
    };
    let steep = bezier([0.0, 0.0, -2.0, 3.0, 1.0, 1.0]);
    let read = sample_fractions(&steep, (0.0, 1.0), periods);
    assert!(longest_step(&steep, &read) <= 0.25, "{read:?}");
}
