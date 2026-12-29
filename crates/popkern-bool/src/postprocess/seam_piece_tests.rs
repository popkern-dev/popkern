use super::*;
use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};

const REACH: f64 = 1e-8;

fn sides(b: &BRep, e: EdgeHandle) -> [FaceHandle; 2] {
    let h = b.edges[e].half_edge;
    let face = |h| b.loops[b.half_edges[h].loop_].face;
    [face(h), face(b.half_edges[h].mate().expect("a mate"))]
}

fn middle(b: &BRep, e: EdgeHandle) -> Point3 {
    let c = b.edges[e].curve.as_ref().expect("a curve");
    c.geometry.point_at(0.5 * (c.t_start + c.t_end))
}

/// A disc drawn across a ball's seam falls in two along it. The piece of the
/// seam between them holds no line the two keep; it carries on the seam that
/// cuts the rest of the ball, and joined with that across it a half disc
/// would be cut by part of it only. The disc's rim lies on no seam.
#[test]
fn a_piece_carries_on_the_seam_a_face_keeps() {
    let ball = BRep::sphere(1.0).expect("ball");
    let seam = ball.edges.keys().find(|&e| {
        let [a, b] = sides(&ball, e);
        a == b
    });
    let at = middle(&ball, seam.expect("a seam"));
    let out = (at - Point3::new(0.0, 0.0, 0.0)).normalized().expect("way");
    // About z, then leant over to stand along `out`.
    let (axis, lean) = (
        Vec3::Z.cross(&out),
        Vec3::Z.cross(&out).length().atan2(out.z),
    );
    let stood = Transform3::translation(0.5 * out.x, 0.5 * out.y, 0.5 * out.z).compose(
        &Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), axis, lean).expect("turn"),
    );
    let rod = BRep::cylinder(0.3, 1.0).and_then(|rod| rod.transform(&stood));
    let rod = rod.expect("rod");
    let drawn = crate::ops::imprint::imprint(&ball, &rod)
        .expect("disc")
        .imprinted_target;
    let (mut within, mut rims) = (None, Vec::new());
    for e in drawn.edges.keys() {
        let [a, b] = sides(&drawn, e);
        if a == b {
            continue;
        }
        if middle(&drawn, e).distance_to(&at) < 0.1 {
            within = Some((e, [a, b]));
        } else {
            rims.push((e, [a, b]));
        }
    }
    let (piece, halves) = within.expect("the seam within the disc");
    let rest = drawn.faces.keys().find(|f| !halves.contains(f));
    let rest = rest.expect("the rest of the ball");
    assert!(!carries_on_a_seam(&drawn, piece, halves, REACH));
    assert!(carries_on_a_seam(&drawn, piece, [rest, halves[0]], REACH));
    assert!(!rims.is_empty());
    for (rim, faces) in rims {
        assert!(!carries_on_a_seam(&drawn, rim, faces, REACH));
    }
}
