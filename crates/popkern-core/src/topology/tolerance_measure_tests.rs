//! The one measure (tolerant modelling contract, item 6).

use crate::geometry::Point3;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::pcurve::Pcurve;
use crate::tolerance::Tolerance;
use crate::topology::tolerance_measure::MeasureDensity;
use crate::topology::{BRep, HalfEdgeHandle};

/// A cube fin (its pcurves are straight in uv), and its uv ends.
fn cube_fin(b: &BRep) -> (HalfEdgeHandle, (f64, f64), (f64, f64)) {
    let (h, pc) = b
        .half_edges
        .iter()
        .find_map(|(h, he)| Some((h, he.pcurve.clone()?)))
        .expect("a fin with a pcurve");
    let (a, z) = (pc.point_at(pc.t_start), pc.point_at(pc.t_end));
    (h, (a.x, a.y), (z.x, z.y))
}

/// A degree-1 pcurve from `s` to `e` on the fin's own parameter range,
/// with a tent of height `h` across the uv line between fractions
/// 0.01 and 0.04, peaking at 0.025: between two of the old measure's
/// 20 stations (0 and 0.05).
fn tented(pc: &Pcurve, s: (f64, f64), e: (f64, f64), h: f64) -> Pcurve {
    let (d, n) = ((e.0 - s.0, e.1 - s.1), (-(e.1 - s.1), e.0 - s.0));
    let len = (n.0 * n.0 + n.1 * n.1).sqrt();
    let at = |f: f64, lift: f64| {
        Point3::new(
            s.0 + d.0 * f + n.0 / len * lift,
            s.1 + d.1 * f + n.1 / len * lift,
            0.0,
        )
    };
    let fr = [0.0, 0.01, 0.025, 0.04, 1.0];
    let lift = [0.0, 0.0, h, 0.0, 0.0];
    let (t0, t1) = (pc.t_start, pc.t_end);
    let mut knots = vec![t0];
    knots.extend(fr.iter().map(|f| t0 + (t1 - t0) * f));
    knots.push(t1);
    let curve = NurbsCurve {
        degree: 1,
        knots,
        control_points: fr.iter().zip(lift).map(|(&f, l)| at(f, l)).collect(),
        weights: vec![1.0; fr.len()],
    };
    let mut out = Pcurve::from_nurbs(curve);
    out.t_start = t0;
    out.t_end = t1;
    out
}

#[test]
fn exact_fins_read_zero_without_projecting() {
    let b = BRep::unit_cube(Tolerance::default()).unwrap();
    for h in b.half_edges.keys() {
        let m = b.fin_measure(h).expect("measurable");
        assert!(m.deviation <= 1e-12, "{m:?}");
        assert!(!m.projected);
        assert!(m.origin_gap <= 1e-12 && m.destination_gap <= 1e-12, "{m:?}");
    }
}

#[test]
fn a_peak_between_the_old_stations_is_measured() {
    // Failing state: the 20-station bound reads the tent's flanks as
    // nothing (both stations either side sit on the line); the one
    // measure's stations land on the tent and refinement reaches its
    // top.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, s, e) = cube_fin(&b);
    let pc = b.half_edges[h].pcurve.clone().unwrap();
    let height = 1.0e-4;
    b.half_edges[h].pcurve = Some(tented(&pc, s, e, height));
    let old = b.half_edge_pcurve_deviation_bound(h).unwrap();
    assert!(old < 1e-12, "the 20-station bound misses the tent: {old}");
    let m = b.fin_measure(h).unwrap();
    assert!(m.projected);
    assert!(
        (height * 0.999..height * 1.01).contains(&m.deviation),
        "measured {} for a tent of {height}",
        m.deviation
    );
}

#[test]
fn a_shift_along_the_curve_is_not_a_deviation() {
    // The image runs the same line at another pace: matched fractions
    // disagree, the point sets coincide. The screen passes the reach,
    // the projection reads zero.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, s, e) = cube_fin(&b);
    let pc = b.half_edges[h].pcurve.clone().unwrap();
    let (t0, t1) = (pc.t_start, pc.t_end);
    let mid = Point3::new(s.0 + (e.0 - s.0) * 0.7, s.1 + (e.1 - s.1) * 0.7, 0.0);
    let curve = NurbsCurve {
        degree: 1,
        knots: vec![t0, t0, (t0 + t1) / 2.0, t1, t1],
        control_points: vec![Point3::new(s.0, s.1, 0.0), mid, Point3::new(e.0, e.1, 0.0)],
        weights: vec![1.0; 3],
    };
    let mut paced = Pcurve::from_nurbs(curve);
    paced.t_start = t0;
    paced.t_end = t1;
    b.half_edges[h].pcurve = Some(paced);
    let m = b.fin_measure(h).unwrap();
    assert!(m.projected, "the matched-fraction screen sees the pace");
    assert!(m.deviation < 1e-9, "{m:?}");
}

#[test]
fn the_reference_density_never_reads_below_production() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, s, e) = cube_fin(&b);
    let pc = b.half_edges[h].pcurve.clone().unwrap();
    b.half_edges[h].pcurve = Some(tented(&pc, s, e, 3.0e-5));
    let prod = b.fin_measure(h).unwrap().deviation;
    let reference = b
        .fin_measure_at(h, MeasureDensity::reference(1024))
        .unwrap()
        .deviation;
    assert!(reference <= prod * (1.0 + 1e-6), "{reference} vs {prod}");
    assert!(reference >= 3.0e-5 * 0.999);
}

#[test]
fn an_end_off_its_vertex_is_an_end_gap() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, _, _) = cube_fin(&b);
    let v = b.half_edges[h].origin;
    b.vertices[v].position.x += 4.0e-6;
    let m = b.fin_measure(h).unwrap();
    assert!((3.99e-6..4.01e-6).contains(&m.origin_gap), "{m:?}");
    assert!(m.destination_gap < 1e-12);
}

#[test]
fn edge_inconsistency_is_the_worst_fin() {
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, s, e) = cube_fin(&b);
    let pc = b.half_edges[h].pcurve.clone().unwrap();
    b.half_edges[h].pcurve = Some(tented(&pc, s, e, 2.0e-5));
    let edge = b.half_edges[h].edge;
    assert_eq!(b.edge_fins(edge).len(), 2);
    let worst = b.edge_inconsistency(edge);
    assert!((2.0e-5 * 0.999..2.0e-5 * 1.01).contains(&worst), "{worst}");
}

/// A degree-1 pcurve from `s` to `e` with `spans` uniform knot spans,
/// its first interior control point lifted `h` across the uv line: a
/// tent inside the first two spans, as a producer dragging an end leaves
/// in a dense fit.
fn hooked(pc: &Pcurve, s: (f64, f64), e: (f64, f64), spans: usize, h: f64) -> Pcurve {
    let (d, n) = ((e.0 - s.0, e.1 - s.1), (-(e.1 - s.1), e.0 - s.0));
    let len = (n.0 * n.0 + n.1 * n.1).sqrt();
    let (t0, t1) = (pc.t_start, pc.t_end);
    let fr: Vec<f64> = (0..=spans).map(|i| i as f64 / spans as f64).collect();
    let mut knots = vec![t0];
    knots.extend(fr.iter().map(|f| t0 + (t1 - t0) * f));
    knots.push(t1);
    let control_points = fr
        .iter()
        .enumerate()
        .map(|(i, &f)| {
            let lift = if i == 1 { h } else { 0.0 };
            Point3::new(
                s.0 + d.0 * f + n.0 / len * lift,
                s.1 + d.1 * f + n.1 / len * lift,
                0.0,
            )
        })
        .collect();
    let curve = NurbsCurve {
        degree: 1,
        knots,
        control_points,
        weights: vec![1.0; spans + 1],
    };
    let mut out = Pcurve::from_nurbs(curve);
    out.t_start = t0;
    out.t_end = t1;
    out
}

#[test]
fn a_hook_inside_a_dense_fits_first_span_is_measured() {
    // Failing state: at 64 stations (none inside the first two of 352
    // spans) the screen read the hooked fin as exact and left it
    // unprojected; two stations a knot span find the tent and the
    // projection refines its top.
    let mut b = BRep::unit_cube(Tolerance::default()).unwrap();
    let (h, s, e) = cube_fin(&b);
    let pc = b.half_edges[h].pcurve.clone().unwrap();
    let height = 1.0e-5;
    b.half_edges[h].pcurve = Some(hooked(&pc, s, e, 352, height));
    let m = b.fin_measure(h).unwrap();
    assert!(m.projected, "{m:?}");
    assert!(
        (height * 0.99..height * 1.01).contains(&m.deviation),
        "{m:?}"
    );
}
