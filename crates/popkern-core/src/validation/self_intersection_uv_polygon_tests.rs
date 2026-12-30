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

/// A point a few nanometres inside a half-millimetre rim is inside, all the
/// way round. Recorded failing state: the polygon was refined to the
/// classifier's own band whatever the caller asked for, and its chords cut
/// points 1.4e-8 deep off.
#[test]
fn a_sharp_question_is_answered_beside_a_rim() {
    use crate::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
    use crate::topology::BRep;
    use crate::validation::FaceUvContainment::{Interior, Outside};
    let radius = 5.0e-4;
    let body = BRep::cylinder(radius, 1.0e-3).expect("a cylinder");
    let cap = |s: &SurfaceGeometry| matches!(s, SurfaceGeometry::Plane { .. });
    let (face, surface) = body
        .faces
        .iter()
        .filter_map(|(f, d)| Some((f, &d.surface.as_ref()?.geometry)))
        .find(|(_, s)| cap(s))
        .expect("a flat cap");
    let rim = body.face_outer_loop_positions(face)[0];
    for k in 0..200 {
        let angle = 0.031_7 * f64::from(k);
        for (depth, side) in [(3.0e-9, Interior), (-3.0e-9, Outside)] {
            let r = radius - depth;
            let p = Point3::new(r * angle.cos(), r * angle.sin(), rim.z);
            let uv = surface.closest_point(&p).expect("a chart point");
            let read = body.face_uv_trim_containment_within(face, surface, uv, f64::EPSILON);
            assert_eq!(read, Some(side), "{depth:e} deep at {angle}");
        }
    }
}
