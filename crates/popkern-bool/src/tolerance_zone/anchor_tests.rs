//! A group grown past the growth cap anchors at its member of least
//! growth: the record end or meeting a shallow crossing's hit fits
//! inside, the hit when members straddle it.

use popkern_core::geometry::Point3;

use super::least_growth;
use crate::tolerance_zone::candidates::{CandidateVertex, Incidence, SourceKind};
use crate::tolerance_zone::tests::{TOL, record_end};

/// An edge-face hit at `x` along the edge, radius half the tolerance.
fn hit(x: f64) -> CandidateVertex {
    CandidateVertex {
        position: Point3::new(x, 0.0, 0.0),
        radius: 0.5 * TOL,
        zone: 0.5 * TOL,
        source: SourceKind::EdgeFaceHit,
        incidence: vec![],
        key: (SourceKind::EdgeFaceHit, 0, 0, 0, 0),
    }
}

/// A record end at `x` with `radius` (its faces' tolerance plus its
/// fit deviation).
fn end_at(record: usize, x: f64, radius: f64) -> CandidateVertex {
    let mut c = record_end(record, 1.0, true, Point3::new(x, 0.0, 0.0));
    c.radius = radius;
    c
}

/// CW-V 8605's group: a hit and a record end 3.9e-4 along a grazing
/// edge. Anchored at the hit (the first member, the edge count a tie),
/// the record ended past the model's imprecision from its vertex; the
/// record end's wider ball holds the hit's with less growth.
#[test]
fn a_record_end_along_a_grazing_edge_anchors_the_hit_beside_it() {
    let cands = vec![hit(0.0), end_at(0, 3.9e-4, 2.2 * TOL)];
    let best = least_growth(&cands, &[0, 1], 1e-3 * TOL, |_| 1);
    assert_eq!(cands[best].source, SourceKind::RecordEndpoint);
}

/// CT-V 7401's group: record ends at the hit and 7e-4 either side of
/// it. The hit is the group's centre and keeps it.
#[test]
fn record_ends_straddling_a_hit_keep_it_as_the_anchor() {
    let cands = vec![
        hit(0.0),
        end_at(0, -7.2e-4, 2.4 * TOL),
        end_at(1, 0.0, 2.0 * TOL),
        end_at(2, 7.6e-4, 2.5 * TOL),
    ];
    let best = least_growth(&cands, &[0, 1, 2, 3], 1e-3 * TOL, |_| 1);
    assert_eq!(cands[best].position, Point3::new(0.0, 0.0, 0.0));
}

/// Members whose growths agree within the tie are decided by the edge
/// count, then by member order.
#[test]
fn equal_growth_is_decided_by_the_edge_count() {
    let cands = vec![end_at(0, 0.0, TOL), end_at(1, 0.0, TOL)];
    assert_eq!(least_growth(&cands, &[0, 1], 1e-3 * TOL, |_| 1), 0);
    let more = |m: usize| if m == 1 { 2 } else { 1 };
    assert_eq!(least_growth(&cands, &[0, 1], 1e-3 * TOL, more), 1);
    assert!(matches!(
        cands[1].incidence[0],
        Incidence::Record { record: 1, .. }
    ));
}
