//! Which way a closed edge is walked, whatever its samples' spacing and
//! its pcurve ends' rounding.

use super::*;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::pcurve::{Pcurve, PcurveGeometry};
use popkern_core::geometry::{SurfaceGeometry, Vec3};
use std::f64::consts::TAU;

fn plane() -> SurfaceGeometry {
    SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// The unit circle from (1, 0) as a closed polyline pcurve, run
/// counter-clockwise (`1.0`) or clockwise (`-1.0`), its last point
/// `slack` along v past its first.
fn circle(sense: f64, slack: f64) -> Pcurve {
    let n = 64;
    let mut points: Vec<Point3> = (0..=n)
        .map(|k| {
            let a = sense * TAU * f64::from(k) / f64::from(n);
            Point3::new(a.cos(), a.sin(), 0.0)
        })
        .collect();
    points[0] = Point3::new(1.0, 0.0, 0.0);
    points[n as usize] = Point3::new(1.0, slack, 0.0);
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|k| f64::from(k) / f64::from(n)));
    knots.push(1.0);
    Pcurve {
        geometry: PcurveGeometry::Nurbs(NurbsCurve {
            degree: 1,
            weights: vec![1.0; points.len()],
            control_points: points,
            knots,
        }),
        t_start: 0.0,
        t_end: 1.0,
    }
}

/// The circle's samples at `fractions` of its counter-clockwise turn.
fn samples(fractions: &[f64]) -> EdgeSamples {
    EdgeSamples {
        fractions: fractions.to_vec(),
        points: fractions
            .iter()
            .map(|f| {
                if *f == 1.0 {
                    Point3::new(1.0, 0.0, 0.0)
                } else {
                    Point3::new((TAU * f).cos(), (TAU * f).sin(), 0.0)
                }
            })
            .collect(),
    }
}

/// Samples crowded at either end of the curve: the pcurve's sense is the
/// same. Read by the nearest sample's index, the crowded samples put a
/// point a sixth of the way round past the middle of the list, and a
/// ball's small loop was walked backwards (YB-E 5222, PK-1400).
#[test]
fn a_closed_edge_is_walked_its_pcurves_way_however_it_is_sampled() {
    let origin = Point3::new(1.0, 0.0, 0.0);
    let spacings: [&[f64]; 4] = [
        &[0.0, 0.25, 0.5, 0.75, 1.0],
        &[0.0, 0.03, 0.06, 0.09, 0.12, 0.16, 0.5, 1.0],
        &[0.0, 0.5, 0.84, 0.88, 0.91, 0.94, 0.97, 1.0],
        &[0.0, 0.35, 0.7, 1.0],
    ];
    for fractions in spacings {
        for (sense, along) in [(1.0, true), (-1.0, false)] {
            let walk = ring_walk_direction(
                &circle(sense, 0.0),
                &plane(),
                &samples(fractions),
                None,
                (&origin, None),
            )
            .unwrap();
            assert_eq!(walk, (true, None, along), "{fractions:?} sense {sense}");
        }
    }
}

/// A pcurve closed in the chart has both ends on one branch: the end a
/// rounding nearer the last exit decides nothing (a ball's union walked
/// the closed edge at a touch backwards, RB-V 18311, PK-1400).
#[test]
fn a_pcurves_end_rounding_does_not_turn_the_walk() {
    let origin = Point3::new(1.0, 0.0, 0.0);
    let uniform = samples(&[0.0, 0.2, 0.4, 0.6, 0.8, 1.0]);
    for slack in [1e-12, -1e-12] {
        for exit in [(1.0, 0.5), (1.0, -0.5)] {
            let (_, entry, forward) = ring_walk_direction(
                &circle(1.0, slack),
                &plane(),
                &uniform,
                Some(exit),
                (&origin, None),
            )
            .unwrap();
            assert_eq!(
                (entry, forward),
                (None, true),
                "slack {slack} exit {exit:?}"
            );
        }
    }
}

/// Three samples go out and back along one chord: their one middle point
/// is second from either end, and the walk read `true` whichever way the
/// pcurve ran. The fin's own way decides, and without one there is no walk.
#[test]
fn three_samples_of_a_closed_edge_are_walked_as_the_fin_runs() {
    let origin = Point3::new(1.0, 0.0, 0.0);
    let three = samples(&[0.0, 0.5, 1.0]);
    for told in [Some(true), Some(false), None] {
        let walk = ring_walk_direction(&circle(-1.0, 0.0), &plane(), &three, None, (&origin, told));
        assert_eq!(walk.map(|w| w.2), told);
    }
}
