use super::*;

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
    ConsumedTrace::through((&a, &b), &samples(points), closed)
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
        let trace = ConsumedTrace::through((&tube, &floor), &line, false);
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
    consume_march(&mut consumed, seed, trace(&line, false), (&a, &b), 0.1);
    assert!(point_near_traces(&seed.point, &consumed, 0.1));
    assert!(!point_near_traces(&seed.point, &consumed[..1], 0.1));
    let on = &samples(&[Point3::new(5.0, 0.0, 0.0)])[0];
    let mut consumed = Vec::new();
    consume_march(&mut consumed, on, trace(&line, false), (&a, &b), 0.1);
    assert_eq!(consumed.len(), 1);
}
