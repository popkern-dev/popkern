use super::*;
use crate::merge::graph::{EdgeSource, NodeSource, Operand};
use popkern_core::geometry::Transform3;
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::FaceHandle;

/// A unit ball let down `depth` through the top of a drum: whether the piece
/// of the ball below the top and the piece of the top inside the rim (`disc`)
/// or outside it are one patch.
fn ball_through_a_top(depth: f64, disc: bool) -> bool {
    let ball = BRep::sphere(1.0).unwrap();
    let drum = BRep::cylinder(3.0, 2.0).unwrap();
    let top = -1.0 + depth;
    let highest = drum.vertices.values().map(|v| v.position.z);
    let down = top - highest.fold(f64::NEG_INFINITY, f64::max);
    let drum = drum
        .transform(&Transform3::translation(0.0, 0.0, down))
        .unwrap();
    let operands = [&ball, &drum];

    let radius = (depth * (2.0 - depth)).sqrt();
    let mut graph = IntersectionGraph::new();
    let node = graph.add_node(Point3::new(radius, 0.0, top), NodeSource::Intersection);
    let rim = CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center: Point3::new(0.0, 0.0, top),
            normal: Vec3::new(0.0, 0.0, 1.0),
            radius,
        },
        t_start: 0.0,
        t_end: std::f64::consts::TAU,
    };
    let is_plane = |f: &FaceHandle| {
        let s = drum.faces[*f].surface.as_ref().unwrap();
        s.geometry.is_plane() && (s.geometry.point_at(0.0, 0.0).z - top).abs() < 1e-9
    };
    let faces = [
        ball.faces.keys().next().unwrap(),
        drum.faces.keys().find(is_plane).unwrap(),
    ];
    let source = EdgeSource::Shared {
        face_a: faces[0],
        face_b: faces[1],
        operands: [Operand::A, Operand::B],
    };
    let (round, back) = graph.add_half_edge_pair(node, node, source, Some(rim));
    let p = Point3::new(0.0, 0.0, top);
    // A loop round the axis has the middle on its left seen from above.
    let piece = |operand: Operand, body: &BRep, face: FaceHandle, middle: bool| {
        let s = body.faces[face].surface.as_ref().unwrap();
        let (u, v) = match &s.geometry {
            // Beside the pole, where the ball's chart has a normal.
            SurfaceGeometry::Sphere { .. } => {
                let beside = Point3::new(radius, 0.0, top);
                s.geometry.closest_point(&beside).unwrap()
            }
            other => other.closest_point(&p).unwrap(),
        };
        let up = (s.geometry.normal_at(u, v).z > 0.0) == s.orientation;
        Fragment {
            face: FaceRef { operand, face },
            outer_loop: vec![if up == middle { round } else { back }],
            inner_loops: Vec::new(),
            chart: None,
        }
    };
    let x = piece(Operand::A, &ball, faces[0], true);
    let y = piece(Operand::B, &drum, faces[1], disc);
    let reps = BTreeMap::from([(round, SpanRep::itself(round))]);
    let reach = Tolerance::default().linear_reach();
    is_one_patch(&graph, (&x, &y), &reps, &operands, reach)
}

/// A cap half a resolution deep lies on the disc its rim cuts out; one a
/// hundred deep does not, nor does the rest of the top, which has the same
/// edge and lies on the edge's other side.
#[test]
fn a_cap_within_the_resolution_lies_on_its_disc() {
    let resolution = Tolerance::default().linear();
    assert!(ball_through_a_top(0.5 * resolution, true));
    assert!(!ball_through_a_top(100.0 * resolution, true));
    assert!(!ball_through_a_top(0.5 * resolution, false));
}
