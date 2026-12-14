use super::*;

/// Every segment scanned: the index's answer must match it.
fn brute(p: &Point3, trace: &ConsumedTrace, radius: f64) -> bool {
    let line = &trace.points;
    if line.len() == 1 {
        return line[0].distance_to(p) < radius;
    }
    line.windows(2)
        .any(|s| point_near_segment(p, &s[0], &s[1], radius))
        || match (trace.closure_gap, line.first(), line.last()) {
            (Some(g), Some(a), Some(b)) => point_near_segment(p, b, a, radius.max(g)),
            _ => false,
        }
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

#[test]
fn chunk_index_agrees_with_every_segment() {
    for n in [1, 2, 16, 17, 18, 33, 101] {
        for trace in [
            ConsumedTrace::open(helix(n)),
            ConsumedTrace::closed(helix(n)),
        ] {
            for i in 0..400 {
                let s = i as f64 * 0.0371;
                let p = Point3::new(1.02 * s.cos(), 0.97 * s.sin(), 0.05 * s * 1.3 - 0.01);
                for radius in [1e-3, 0.03, 0.2] {
                    assert_eq!(
                        point_near_polylines(&p, std::slice::from_ref(&trace), radius),
                        brute(&p, &trace, radius),
                        "n {n} sample {i} radius {radius}"
                    );
                }
            }
        }
    }
}

/// A point within the radius of a run's segment but outside the run's
/// box: found only because the box is padded by the radius.
#[test]
fn point_beside_a_box_is_near() {
    let line: Vec<Point3> = (0..40).map(|k| Point3::new(k as f64, 0.0, 0.0)).collect();
    let trace = ConsumedTrace::open(line);
    let p = Point3::new(20.0, 0.4, 0.0);
    assert!(point_near_polylines(&p, std::slice::from_ref(&trace), 0.5));
    assert!(!point_near_polylines(&p, std::slice::from_ref(&trace), 0.3));
    let past_end = Point3::new(39.4, 0.0, 0.0);
    assert!(point_near_polylines(
        &past_end,
        std::slice::from_ref(&trace),
        0.5
    ));
}

/// A seed its own trace no longer runs through is consumed all the same.
#[test]
fn a_marched_seed_is_consumed() {
    let seed = Point3::new(5.0, 1.0, 0.0);
    let line = || vec![Point3::new(0.0, 0.0, 0.0), Point3::new(9.0, 0.0, 0.0)];
    let mut consumed = Vec::new();
    consume_march(&mut consumed, &seed, (line(), false), 0.1);
    assert!(point_near_polylines(&seed, &consumed, 0.1));
    assert!(!point_near_polylines(&seed, &consumed[..1], 0.1));
    let on = Point3::new(5.0, 0.0, 0.0);
    let mut consumed = Vec::new();
    consume_march(&mut consumed, &on, (line(), false), 0.1);
    assert_eq!(consumed.len(), 1);
}
