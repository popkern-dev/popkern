//! Point classification against single-face NURBS bodies: the ray
//! classifier's face box contains a NURBS face spanning its whole
//! chart (the control net's hull, not a grid of samples), and a hit
//! past a closed chart's seam is read a period over, not skipped as a
//! phantom of the padded window. Tier scenes 5469 (BY-N, a cylinder in
//! a NURBS ball 8.5e-4 across) and 15795 (RT-N, a torus in a revolved
//! NURBS vase) declined `RelationUndecided`: a probe inside the outer
//! body voted outside.

use popkern_bool::{PointClassification, point_in_solid_final};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn script(source: &str, label: &str) -> BRep {
    let mut host = popkern_rhai::ScriptHost::with_options(Default::default());
    let run = host
        .run(source, label)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    run.model.expect("model").to_parts_all().expect("parts")[0]
        .brep()
        .clone()
}

/// A turn off every axis (the corpus scenes are placed so): a box
/// sampled on the chart's grid then misses the surface's extremes.
fn turn() -> Transform3 {
    Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7)
        .expect("rotation")
}

/// `p`, given in the body's own frame, classified against the body
/// turned by [`turn`].
fn classify(body: &BRep, p: Point3) -> PointClassification {
    let boxes = popkern_bool::face_bounding_boxes(body);
    let p = turn().apply_point(&p);
    point_in_solid_final(&p, body, &boxes, &Tolerance::default()).expect("classifies")
}

/// The revolved vase of the corpus's R kind: a spline profile turned
/// a full circle about z, its chart closed round u with the seam on
/// the +x half-plane.
fn vase() -> BRep {
    script(
        "let m = model(#{ unit: `m` });\nm.profile(xz()).path(0.0, 0.0).line_to(0.9, 0.0)\
         .spline_to([[1.25, 0.7], [0.7, 1.4], [0.6, 2.0]], #{})\
         .line_to(0.0, 2.0).close().sketch(\"vase\")\
         .revolve(axis_at([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), full_circle());\nm",
        "vase",
    )
}

/// The placement of tier scene 15795 (RT-N), whose rays from a torus
/// held in the vase crossed the wall just below the seam.
fn scene_15795() -> Transform3 {
    Transform3 {
        matrix: [
            [
                0.5423894713943784,
                0.11091049737179842,
                0.8327739926854509,
                2.3236027036505513,
            ],
            [
                0.837648890667898,
                0.004688484717810137,
                -0.5461889362426622,
                -1.0749971688918922,
            ],
            [
                -0.0644825347157425,
                0.9938193395601593,
                -0.09036107033917809,
                0.9907858658757513,
            ],
            [0.0, 0.0, 0.0, 1.0],
        ],
    }
}

/// Points through the vase's interior, on both sides of the seam and
/// away from it, under the scene's placement: some rays cross the wall
/// just below the seam, a hit the padded window reports below u = 0.
#[test]
fn points_in_a_revolved_nurbs_body_classify_inside_across_its_seam() {
    let place = scene_15795();
    let body = vase().transform(&place).expect("places");
    let boxes = popkern_bool::face_bounding_boxes(&body);
    let mut wrong = Vec::new();
    for z in [0.3, 0.6, 0.9, 1.2, 1.5] {
        for i in -4..=4 {
            for j in -4..=4 {
                let (x, y) = (0.12 * f64::from(i), 0.12 * f64::from(j));
                if x * x + y * y > 0.25 {
                    continue;
                }
                let p = place.apply_point(&Point3::new(x, y, z));
                let c = point_in_solid_final(&p, &body, &boxes, &Tolerance::default())
                    .expect("classifies");
                if c != PointClassification::Inside {
                    wrong.push((p, c));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "inside points misread: {wrong:?}");
}

/// A NURBS ball (both v rows collapsed, one face over its whole chart)
/// at a thousandth scale: points through its interior classify inside.
#[test]
fn points_in_a_small_nurbs_ball_classify_inside() {
    let ball = script(
        r#"fn ball_net(r) {
    let w = sqrt(0.5);
    let ci = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0], [-1.0, -1.0], [0.0, -1.0], [1.0, -1.0], [1.0, 0.0]];
    let cw = [1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let mer = [[0.0, -r], [r, -r], [r, 0.0], [r, r], [0.0, r]];
    let mw = [1.0, w, 1.0, w, 1.0];
    let net = [];
    let wts = [];
    for i in 0..9 {
        let row = [];
        let wr = [];
        for j in 0..5 {
            row.push([mer[j][0] * ci[i][0], 1.15 * mer[j][0] * ci[i][1], 0.95 * mer[j][1]]);
            wr.push(cw[i] * mw[j]);
        }
        net.push(row);
        wts.push(wr);
    }
    #{ net: net, weights: wts }
}
let m = model(#{ unit: `m` });
let b = ball_net(1.0);
m.sheet_nurbs(b.net, #{ degree: [2, 2], weights: b.weights,
knots: [[0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]] });
m"#,
        "ball",
    )
    .transform(&Transform3::scale_uniform(8.5e-4))
    .and_then(|b| b.transform(&turn()))
    .expect("scales");
    let mut wrong = Vec::new();
    for i in -3..=3 {
        for j in -3..=3 {
            for k in -3..=3 {
                let f = |n: i32| 0.2 * f64::from(n) * 8.5e-4;
                if i * i + j * j + k * k > 14 {
                    // Past 0.75 of the radius: not surely inside the
                    // squashed ball.
                    continue;
                }
                let p = Point3::new(f(i), f(j), f(k));
                let c = classify(&ball, p);
                if c != PointClassification::Inside {
                    wrong.push((p, c));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "inside points misread: {wrong:?}");
}
