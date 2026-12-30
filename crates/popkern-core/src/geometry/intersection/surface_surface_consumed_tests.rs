use super::*;
use crate::geometry::PortableMath;
use std::f64::consts::PI;

/// Two planes crossing along the x axis, whose curve's heading is the axis.
fn planes() -> (SurfaceGeometry, SurfaceGeometry) {
    let plane = |normal, v_axis| SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis,
    };
    let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    (plane(z, y), plane(y * -1.0, z))
}

fn samples(points: &[Point3]) -> Vec<MarchSample> {
    let at = |p: &Point3| MarchSample {
        u1: p.x,
        v1: p.y,
        u2: p.x,
        v2: p.z,
        point: *p,
    };
    points.iter().map(at).collect()
}

fn trace(points: &[Point3], closed: bool) -> ConsumedTrace {
    let (a, b) = planes();
    ConsumedTrace::through((&a, &b), &samples(points), closed, &Tolerance::default())
}

/// A helix of `n` points (runs of the index cross many chunks, the last
/// one short).
fn helix(n: usize) -> Vec<Point3> {
    (0..n)
        .map(|k| {
            let t = k as f64 * 0.13;
            Point3::new(t.cos(), t.sin(), 0.05 * t)
        })
        .collect()
}

/// Every arc scanned: the index's answer must match it.
fn brute(p: &Point3, trace: &ConsumedTrace, radius: f64) -> bool {
    trace.arcs.iter().any(|a| a.distance_to(p) < radius)
        || trace
            .closing
            .is_some_and(|(a, gap)| a.distance_to(p) < radius.max(gap))
}

#[test]
fn chunk_index_agrees_with_every_arc() {
    for n in [1, 2, 16, 17, 18, 33, 101] {
        for trace in [trace(&helix(n), false), trace(&helix(n), true)] {
            for i in 0..400 {
                let s = i as f64 * 0.0371;
                let p = Point3::new(1.02 * s.cos(), 0.97 * s.sin(), 0.05 * s * 1.3 - 0.01);
                for radius in [1e-3, 0.03, 0.2] {
                    assert_eq!(
                        trace.passes(&p, radius),
                        brute(&p, &trace, radius),
                        "n {n} sample {i} radius {radius}"
                    );
                }
            }
        }
    }
}

/// A point within the radius of a run's arc but outside the run's box:
/// found only because the box is padded by the radius.
#[test]
fn point_beside_a_box_is_near() {
    let line: Vec<Point3> = (0..40).map(|k| Point3::new(k as f64, 0.0, 0.0)).collect();
    let trace = trace(&line, false);
    let p = Point3::new(20.0, 0.4, 0.0);
    assert!(trace.passes(&p, 0.5));
    assert!(!trace.passes(&p, 0.3));
    assert!(trace.passes(&Point3::new(39.4, 0.0, 0.0), 0.5));
}

/// A seed on the curve between two samples steps apart: far off their
/// chord, on the arc.
#[test]
fn a_seed_between_samples_is_on_the_curve() {
    let tube = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
    };
    let (floor, _) = planes();
    let at = |a: f64| MarchSample {
        u1: a,
        v1: 0.0,
        u2: a.cos(),
        v2: a.sin(),
        point: Point3::new(a.cos(), a.sin(), 0.0),
    };
    let line = [at(0.5), at(0.51), at(0.52)];
    let on = at(0.505).point;
    let chord = line[0].point + (line[1].point - line[0].point) * 0.5;
    assert!(chord.distance_to(&on) > 1e-5);
    for line in [line.to_vec(), line.iter().rev().cloned().collect()] {
        let trace = ConsumedTrace::through((&tube, &floor), &line, false, &Tolerance::default());
        assert!(trace.passes(&on, 1e-9));
        assert!(!trace.passes(&chord, 1e-6));
    }
}

/// A seed its own trace no longer runs through is consumed all the same.
#[test]
fn a_marched_seed_is_consumed() {
    let (a, b) = planes();
    let line = [Point3::new(0.0, 0.0, 0.0), Point3::new(9.0, 0.0, 0.0)];
    let seed = &samples(&[Point3::new(5.0, 1.0, 0.0)])[0];
    let mut consumed = Vec::new();
    consume_march(
        &mut consumed,
        seed,
        trace(&line, false),
        (&a, &b),
        (0.1, &Tolerance::default()),
    );
    assert!(point_near_traces(&seed.point, &consumed, 0.1));
    assert!(!point_near_traces(&seed.point, &consumed[..1], 0.1));
    let on = &samples(&[Point3::new(5.0, 0.0, 0.0)])[0];
    let mut consumed = Vec::new();
    consume_march(
        &mut consumed,
        on,
        trace(&line, false),
        (&a, &b),
        (0.1, &Tolerance::default()),
    );
    assert_eq!(consumed.len(), 1);
}

/// A ball of radius 10 and a rod of radius 5 through its middle touch at
/// (10, 0, 0), where their curve crosses itself. The normals are parallel
/// there and tell no heading; the first arc bends as its other end says. So
/// too where the ball has a pole there and its chart tells no bending, the one
/// across the pole read (corpus SW-V 6477: a heading of rounding was taken,
/// the arc bulged off the arm, and the next arm's seed was on no trace).
#[test]
fn a_trace_leaves_a_tangent_crossing_along_its_curve() {
    for poles in [(0.0, 1.0), (1.0, 0.0), (-1.0, 0.0)] {
        let poles = Vec3::new(poles.0, 0.0, poles.1);
        for thick in [5.0, 2.0] {
            leaves_along_its_curve(poles, thick);
        }
    }
}

/// The ball with `poles`, the rod `thick` in radius.
fn leaves_along_its_curve(poles: Vec3, thick: f64) {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 10.0,
        axis: poles,
    };
    let rod = SurfaceGeometry::Cylinder {
        origin: Point3::new(10.0 - thick, 0.0, 0.0),
        axis,
        radius: thick,
    };
    let at = |turn: f64| {
        let point = Point3::new(
            10.0 - thick + thick * turn.pcos(),
            thick * turn.psin(),
            2.0 * ((10.0 - thick) * thick).sqrt() * (0.5 * turn).psin(),
        );
        let ((u1, v1), (u2, v2)) = (
            ball.closest_point(&point).expect("on the ball"),
            rod.closest_point(&point).expect("on the rod"),
        );
        MarchSample {
            u1,
            v1,
            u2,
            v2,
            point,
        }
    };
    // An end as a march finds it: the crossing to within the tolerance, its
    // normals' cross product some way between the two branches.
    let tolerance = Tolerance::default();
    for (du, dv) in [(1.0e-9, 3.0e-9), (0.0, 0.0), (1.0e-9, -2.0e-9)] {
        let mut end = at(0.0);
        // The pole itself, as a march ends there. Past the half turn of the
        // far one its sine is rounding, and the chart tells a normal by it.
        if poles.x != 0.0 {
            end.v1 = if poles.x > 0.0 { 0.0 } else { PI };
        }
        end.u2 += du;
        end.v2 += dv;
        let line = [end, at(0.05), at(0.1)];
        let trace = ConsumedTrace::through((&ball, &rod), &line, false, &tolerance);
        for turn in [0.01, 0.02, 0.03, 0.04] {
            assert!(
                trace.passes(&at(turn).point, 1e-5),
                "{poles:?} {thick} {turn}"
            );
        }
    }
}
