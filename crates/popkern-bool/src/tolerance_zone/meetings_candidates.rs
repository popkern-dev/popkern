//! The vertex table's candidates where records meet: each meeting the
//! search finds (`meetings::record_meetings_over`) as a candidate inside
//! its records and on their faces.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;

use super::candidates::{CandidateVertex, Incidence, SourceKind};
use super::meetings::RecordMeeting;
use crate::intersect::IntersectionRecord;

/// The candidates of the records' meetings: each lies inside its
/// records (an interior incidence on each; on both branches of a record
/// meeting itself) and on their faces, with the radius of the faces'
/// tolerances and the zone the meeting measured.
pub(super) fn meeting_candidates(
    operands: super::operands::Operands<'_>,
    records: &[IntersectionRecord],
    linear: f64,
) -> Vec<CandidateVertex> {
    let mut out = Vec::new();
    let bodies_of = |k: usize| {
        let [i, j] = operands.pair(k);
        (operands.body(i), operands.body(j))
    };
    let radius_of = |k: usize| {
        let (a, b) = bodies_of(k);
        let r = &records[k];
        super::meetings_sample::face_tol(a, r.face_a, linear)
            + super::meetings_sample::face_tol(b, r.face_b, linear)
    };
    let widest = (0..records.len())
        .map(radius_of)
        .fold(2.0 * linear, f64::max);
    let found = super::meetings::record_meetings_over(records, |k| operands.pair(k), widest);
    if popkern_core::trace::trace_enabled("arrangement") {
        super::meetings_tangent::trace_meetings(records, &found);
    }
    let reach = popkern_core::tolerance::Tolerance::default()
        .with_linear(linear)
        .linear_reach();
    // A record's fit deviation at `s`: its point off its two surfaces.
    let deviation = |k: usize, s: f64| {
        let r = &records[k];
        let (a, b) = bodies_of(k);
        super::candidates::record_fit_deviation(a, b, r, false, &r.curve.curve_3d.point_at(s))
    };
    // Records of different body pairs passing within the search radius
    // but not within the reach where they run parallel are one place
    // only where they come within the reach: their stretch searched
    // again at the reach gives those passes (two rims 1.5e-6 deep in
    // each other cross twice 3.2e-3 apart, and pass 1.5e-6 apart
    // between; one pair's records are re-placed at their exact contact
    // instead, `meetings_tangent`).
    let expand = |m: RecordMeeting| -> Vec<RecordMeeting> {
        let [i, j] = m.records;
        let accept = reach + deviation(i, m.params[0]) + deviation(j, m.params[1]);
        if i == j || operands.pair(i) == operands.pair(j) || m.gap <= accept {
            return vec![m];
        }
        let (ci, cj) = (&records[i].curve.curve_3d, &records[j].curve.curve_3d);
        let span = m.zone + widest;
        let mut found: Vec<(f64, f64, f64)> = Vec::new();
        for wi in windows(ci, m.params[0], span, linear) {
            for wj in windows(cj, m.params[1], span, linear) {
                for f in passes_in((ci, wi), (cj, wj), accept) {
                    let p = ci.point_at(f.0);
                    if found
                        .iter()
                        .all(|g| ci.point_at(g.0).distance_to(&p) > accept)
                    {
                        found.push(f);
                    }
                }
            }
        }
        found
            .into_iter()
            .map(|(si, sj, gap)| {
                let (p, q) = (ci.point_at(si), cj.point_at(sj));
                let (ti, tj) = (ci.tangent_at(si), cj.tangent_at(sj));
                RecordMeeting {
                    records: m.records,
                    params: [si, sj],
                    point: Point3::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y), 0.5 * (p.z + q.z)),
                    gap,
                    zone: 0.0,
                    sin_angle: ti.cross(&tj).length() / (ti.length() * tj.length()).max(1e-300),
                }
            })
            .collect()
    };
    let mut crossings: Vec<Point3> = Vec::new();
    out.extend(found.into_iter().flat_map(expand).filter_map(|mut m| {
        let [i, j] = m.records;
        let mut radius = radius_of(i).max(radius_of(j));
        // A meeting of one face pair's records is a tangent crossing:
        // it stands at the exact contact (`meetings_tangent`).
        let one_pair = operands.pair(i) == operands.pair(j);
        if let Some((point, params, pass)) = one_pair
            .then(|| {
                super::meetings_tangent::tangent_crossing(
                    bodies_of(i),
                    records,
                    (i, j),
                    (m.point, m.params),
                    linear,
                )
            })
            .flatten()
        {
            (m.point, m.params, m.gap) = (point, params, 0.0);
            radius = radius.max(pass * (1.0 + 1e-9));
            crossings.push(point);
        }
        // Two records meet where they are one place: within the linear
        // reach of each other, plus each record's own fit deviation
        // there (its point off its two surfaces), as an edge meets a
        // face within the reach (PK-1180).
        if m.gap > radius.min(reach + deviation(i, m.params[0]) + deviation(j, m.params[1])) {
            return None;
        }
        // A meeting at one record's end (another record passing
        // through the end of this one) is that end, whose candidate
        // exists already: the meeting adds only the other record's
        // pave, and joins the end by proximity. Carrying the end too
        // put it a whole circle along a closed record from that
        // record's other end, and the two stayed apart.
        let end_of = |r: &IntersectionRecord, s: f64| {
            let c = &r.curve.curve_3d;
            let (lo, hi) = c.parameter_range();
            let reach = m.zone.max(radius) + radius;
            if super::meetings_line::length_between(c, lo, s).abs() <= reach {
                Some(false)
            } else if super::meetings_line::length_between(c, s, hi).abs() <= reach {
                Some(true)
            } else {
                None
            }
        };
        let mut incidence: Vec<Incidence> = [(i, m.params[0]), (j, m.params[1])]
            .into_iter()
            .filter(|&(r, s)| end_of(&records[r], s).is_none())
            .map(|(record, s)| Incidence::Record {
                record,
                s,
                end: None,
            })
            .collect();
        for k in [i, j] {
            for (operand, face) in operands.record_faces(k, &records[k]) {
                let inc = Incidence::Face {
                    operand,
                    face,
                    uv: None,
                };
                if !incidence.contains(&inc) {
                    incidence.push(inc);
                }
            }
        }
        Some(CandidateVertex {
            position: m.point,
            radius,
            zone: m.zone.max(radius),
            source: SourceKind::RecordMeeting,
            incidence,
            key: (
                SourceKind::RecordMeeting,
                i,
                j as u64,
                m.params[0].to_bits(),
                m.params[1].to_bits(),
            ),
        })
    }));
    super::meetings_tangent::merge_at_crossings(out, &crossings, linear)
}

/// Stations of a window searched for its passes.
const WINDOW_STATIONS: usize = 512;

/// Where `ci` over `wi` passes `cj` over `wj` within `accept`, as
/// `(si, sj, gap)`: one place per stretch of `ci` within `accept` of
/// `cj`, where the two come nearest in it (a crossing, where they
/// cross). The distance from `ci` to `cj` is sampled over the window,
/// its local minima refined; minima joined by stations within `accept`
/// are one pass. The sampled pass search places a shallow crossing
/// where the curves run parallel in its stretch, anywhere in it.
fn passes_in(
    (ci, wi): (&NurbsCurve, (f64, f64)),
    (cj, wj): (&NurbsCurve, (f64, f64)),
    accept: f64,
) -> Vec<(f64, f64, f64)> {
    use popkern_core::geometry::curve::closest_point_in_window;
    let dist = |s: f64| {
        let p = ci.point_at(s);
        let t = closest_point_in_window(cj, &p, wj.0, wj.1);
        (p.distance_to(&cj.point_at(t)), t)
    };
    let n = WINDOW_STATIONS;
    let xs: Vec<f64> = (0..=n)
        .map(|k| wi.0 + (wi.1 - wi.0) * k as f64 / n as f64)
        .collect();
    let ds: Vec<f64> = xs.iter().map(|&x| dist(x).0).collect();
    // (station, s, t, gap) of each refined minimum within `accept`.
    let mut minima: Vec<(usize, f64, f64, f64)> = Vec::new();
    for k in 0..=n {
        let before = if k > 0 { ds[k - 1] } else { f64::INFINITY };
        let after = ds.get(k + 1).copied().unwrap_or(f64::INFINITY);
        if ds[k] > before || ds[k] > after {
            continue;
        }
        let (lo, hi) = (xs[k.saturating_sub(1)], xs[(k + 1).min(n)]);
        let s = super::meetings_foot::golden_min(lo, hi, |x| dist(x).0);
        let (gap, t) = dist(s);
        if gap <= accept {
            minima.push((k, s, t, gap));
        }
    }
    let mut out: Vec<(usize, f64, f64, f64)> = Vec::new();
    for m in minima {
        match out.last_mut() {
            Some(last) if ds[last.0..=m.0].iter().all(|&d| d <= accept) => {
                if m.3 < last.3 {
                    *last = m;
                }
            }
            _ => out.push(m),
        }
    }
    out.into_iter().map(|(_, s, t, gap)| (s, t, gap)).collect()
}

/// The parameter windows of `c` reaching `length` along it either side
/// of `s` (by its speed there): one within its range, and on a closed
/// curve (its ends within `linear`) the part past an end wrapped round
/// from the other.
fn windows(c: &NurbsCurve, s: f64, length: f64, linear: f64) -> Vec<(f64, f64)> {
    let (lo, hi) = c.parameter_range();
    let ds = length / c.tangent_at(s).length().max(1e-300);
    let mut out = vec![((s - ds).max(lo), (s + ds).min(hi))];
    if c.point_at(lo).distance_to(&c.point_at(hi)) <= linear {
        let period = hi - lo;
        if s - ds < lo {
            out.push(((s - ds + period).max(lo), hi));
        }
        if s + ds > hi {
            out.push((lo, (s + ds - period).min(hi)));
        }
    }
    out
}
