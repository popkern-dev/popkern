use super::*;
use popkern_core::topology::BRep;

const RADIUS: f64 = 1e-8;

/// A unit cube, an edge of it, and a ball of radius 1 whose face stands
/// `depth` over the edge's middle.
fn edge_under_a_ball(depth: f64) -> (BRep, BRep, EdgeHandle, FaceHandle) {
    let cube = BRep::unit_cube().expect("cube");
    let bottom = |p: &Point3| p.y.abs() < 1e-12 && p.z.abs() < 1e-12;
    let edge = cube.edges.iter().find(|(_, e)| {
        let c = e.curve.as_ref().expect("a line");
        bottom(&c.geometry.point_at(c.t_start)) && bottom(&c.geometry.point_at(c.t_end))
    });
    let edge = edge.expect("the edge along x").0;
    let middle = Point3::new(0.5, 0.0, depth - 1.0);
    let ball = BRep::sphere(1.0)
        .and_then(|b| {
            b.transform(&popkern_core::geometry::transform::Transform3::translation(
                middle.x, middle.y, middle.z,
            ))
        })
        .expect("ball");
    let face = ball.faces.keys().next().expect("its face");
    (cube, ball, edge, face)
}

/// Candidates on the edge at `x`, the first a hit, the rest curve ends.
fn on_edge(xs: &[f64], cube: &BRep, edge: EdgeHandle, face: FaceHandle) -> Vec<CandidateVertex> {
    let c = cube.edges[edge].curve.as_ref().expect("a line");
    let one = |(k, &x): (usize, &f64)| {
        let position = Point3::new(x, 0.0, 0.0);
        let t = c.geometry.closest_point(&position).expect("its foot");
        let source = if k == 0 {
            SourceKind::EdgeFaceHit
        } else {
            SourceKind::RecordEndpoint
        };
        CandidateVertex {
            position,
            radius: RADIUS,
            zone: RADIUS,
            source,
            incidence: vec![
                Incidence::Edge {
                    operand: 0,
                    edge,
                    t,
                },
                Incidence::Face {
                    operand: 1,
                    face,
                    uv: None,
                },
            ],
            key: (source, 0, k as u64, 0, 0),
        }
    };
    xs.iter().enumerate().map(one).collect()
}

/// An edge half a resolution inside a ball crosses it twice, 0.2 mm apart, and
/// its touch midway is dropped for the two. Beside one crossing only, or where
/// the edge stands out of the ball by more than the resolution between them,
/// the hit is a place.
#[test]
fn a_touch_between_two_crossings_is_no_place() {
    let half = (2.0 * 0.5 * RADIUS).sqrt();
    let left_by = |depth: f64, xs: &[f64]| {
        let (cube, ball, edge, face) = edge_under_a_ball(depth);
        let mut cands = on_edge(xs, &cube, edge, face);
        let given = drop_straddled(&mut cands, Operands::two([&cube, &ball]));
        (cands.len(), given.len())
    };
    let both = [0.5, 0.5 - half, 0.5 + half];
    assert_eq!(left_by(0.5 * RADIUS, &both), (2, 2));
    assert_eq!(left_by(0.5 * RADIUS, &both[..2]), (2, 0));
    // Two resolutions deep the middle is told from the crossings.
    let deep = (2.0 * 2.0 * RADIUS).sqrt();
    let deep = [0.5, 0.5 - deep, 0.5 + deep];
    assert_eq!(left_by(2.0 * RADIUS, &deep), (3, 0));
}
