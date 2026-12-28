//! `closest_on_piece` on open and closed pieces (PK-777).

use std::f64::consts::TAU;

use popkern_core::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use popkern_core::geometry::{Point3, Vec3};

use super::super::graph::{EdgeSource, IntersectionGraph};
use super::{closest_on_piece, remove_common_block_duplicates};

fn rim(window: (f64, f64)) -> CurveOnEdge {
    CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: Point3::new(-6.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            radius: 4.5,
        },
        t_start: window.0,
        t_end: window.1,
    }
}

#[test]
fn a_point_just_short_of_a_closed_rims_closing_end_lies_on_it() {
    // Measured: a point just short of a [0, 2π] rim's closing end read
    // 0.30 away — the opening end's sample tied the closing end's (the
    // tie breaks on the last ulp of the two evaluations) and the polish
    // clamped at the opening end. Windows at many phases and points on
    // both sides of the joint hit both tie breaks.
    let mut off = Vec::new();
    for k in 0..48 {
        let a = -3.0 + 0.137 * k as f64;
        for window in [(a, a + TAU), (a + TAU, a)] {
            let piece = rim(window);
            for dt in [-0.13, -0.07, -0.01, 0.01, 0.07, 0.13] {
                let p = piece.geometry.point_at(a + dt);
                let (_, d) = closest_on_piece(&piece, &p);
                if d > 1e-9 {
                    off.push((window, dt, d));
                }
            }
        }
    }
    assert!(
        off.is_empty(),
        "{} off: {:?}",
        off.len(),
        &off[..off.len().min(4)]
    );
}

#[test]
fn an_open_piece_still_measures_to_its_own_window() {
    // A point on the carrier past the window's end is NOT on the piece.
    let piece = rim((0.5, 2.0));
    let p = piece.geometry.point_at(3.0);
    let (t, d) = closest_on_piece(&piece, &p);
    assert!((t - 2.0).abs() < 1e-9 && d > 1.0, "t {t} d {d}");
}

/// A rim cut at two places, and the curve another face meets it in, cut at
/// the same two: both arcs of each join the two vertices, and each arc of
/// the rim is the curve's arc along it. Taken as the first arc between them,
/// one was left beside its copy (a real part, jack_in_the_box).
#[test]
fn both_arcs_of_a_rim_are_the_curves_own() {
    use popkern_core::geometry::curve_account::CurveAccount;
    use popkern_core::geometry::curve_on_surface::CurveOnSurface;
    use popkern_core::topology::{EdgeHandle, FaceHandle};

    use crate::intersect::IntersectionRecord;
    use crate::merge::graph::{FaceRef, NodeSource, Operand};
    use crate::tolerance_zone::table::RecordEdgeBlock;

    let halves = [(0.0, 0.5 * TAU), (0.5 * TAU, TAU)].map(rim);
    let ends = [0.0, 0.5 * TAU].map(|t| halves[0].geometry.point_at(t));
    let face = FaceHandle::default();
    let edge = EdgeHandle::default();
    let source = EdgeSource::Shared {
        face_a: face,
        face_b: face,
        operands: [Operand::A, Operand::B],
    };
    let mut graph = IntersectionGraph::new();
    let nodes = ends.map(|p| graph.add_node(p, NodeSource::Intersection));
    let a = FaceRef {
        operand: Operand::A,
        face,
    };
    for source in [source, EdgeSource::Original(Operand::A, edge)] {
        for (k, half) in halves.iter().enumerate() {
            let (from, to) = (nodes[k], nodes[1 - k]);
            let (h, _) = graph.add_half_edge_pair(from, to, source.clone(), Some(half.clone()));
            graph.set_half_edge_face(h, a);
        }
    }
    // Which faces it lies on is all that is read of a record here.
    let chord = popkern_core::geometry::NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: ends.to_vec(),
        weights: vec![1.0; 2],
    };
    let record = IntersectionRecord {
        face_a: face,
        face_b: face,
        curve: CurveOnSurface {
            curve_3d: chord.clone(),
            curve_uv1: chord.clone(),
            curve_uv2: chord,
            is_closed: false,
            account: CurveAccount::given(false),
        },
        is_tangent: false,
        is_coincident: false,
    };
    let records = [record.clone(), record];
    let blocks = [0, 1].map(|record| RecordEdgeBlock {
        record,
        operand: 0,
        edge,
        ends: [ends[record], ends[1 - record]],
    });
    let dropped = remove_common_block_duplicates(&mut graph, &blocks, &records, 1e-8);
    assert_eq!(dropped, 2, "each arc of the rim has its copy");
}
