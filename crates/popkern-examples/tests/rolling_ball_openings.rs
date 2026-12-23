//! Every edge of a convex solid rounded on the rolling ball, at corners
//! of three faces and more (PK-1395).
//!
//! A solid is given by its face planes. Rounding every edge at radius `r`
//! leaves the union of the balls of radius `r` inside it, whose volume
//! is Steiner's: with `K'` the solid each of whose planes moved in by `r`,
//! `V(K') + S(K') r + sum(L a / 2) r^2 + 4/3 pi r^3`, over `K'`'s edges of
//! length `L` and turning angle `a`. The oracle reads `K'` from the
//! planes alone, so a corner of four faces that splits into two balls and
//! the ridge between them, or of six into a chain of them, is judged
//! without knowing how it splits. Each case runs as drawn, turned out of
//! every axis plane, and as a cavity (the corners concave).

use std::f64::consts::PI;

use popkern_blend::{
    CornerCapPreference, CornerConstruction, CornerMethod, FilletOptions, FilletRadius, FilletSpec,
    fillet_edges,
};
use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_measure::body_volume;

const O: Point3 = Point3 {
    x: 0.0,
    y: 0.0,
    z: 0.0,
};

/// A face plane: unit outward normal and offset (`n · p <= d`).
type Plane = (Vec3, f64);

fn planes(raw: &[([f64; 3], f64)]) -> Vec<Plane> {
    raw.iter()
        .map(|&([x, y, z], d)| {
            let n = Vec3::new(x, y, z);
            (n * (1.0 / n.length()), d / n.length())
        })
        .collect()
}

/// A pyramid standing on z = 0, its apex at `h`, with sloping face
/// normals `slopes`.
fn cone(h: f64, slopes: &[[f64; 3]]) -> Vec<Plane> {
    let mut raw: Vec<([f64; 3], f64)> = slopes.iter().map(|&n| (n, n[2] * h)).collect();
    raw.push(([0.0, 0.0, -1.0], 0.0));
    planes(&raw)
}

/// Steiner's volume of the planes' solid rounded by `r`.
fn rounded_volume(planes: &[Plane], r: f64) -> f64 {
    let n = planes.len();
    let d: Vec<f64> = planes.iter().map(|p| p.1 - r).collect();
    let mut corners: Vec<(Vec3, Vec<usize>)> = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let (a, b, c) = (planes[i].0, planes[j].0, planes[k].0);
                let det = a.dot(&b.cross(&c));
                if det.abs() < 1e-9 {
                    continue;
                }
                let p =
                    (b.cross(&c) * d[i] + c.cross(&a) * d[j] + a.cross(&b) * d[k]) * (1.0 / det);
                let on = |s: usize| planes[s].0.dot(&p) - d[s];
                if (0..n).any(|s| on(s) > 1e-9)
                    || corners.iter().any(|(q, _)| (*q - p).length() < 1e-9)
                {
                    continue;
                }
                corners.push((p, (0..n).filter(|&s| on(s).abs() < 1e-9).collect()));
            }
        }
    }
    let (mut volume, mut area, mut turning) = (0.0, 0.0, 0.0);
    for (s, (normal, _)) in planes.iter().enumerate() {
        let mut ring: Vec<Vec3> = corners
            .iter()
            .filter(|(_, on)| on.contains(&s))
            .map(|(p, _)| *p)
            .collect();
        let middle =
            ring.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p) * (1.0 / ring.len() as f64);
        let x = (ring[0] - middle).normalized().unwrap();
        let y = normal.cross(&x);
        let angle = |p: &Vec3| (*p - middle).dot(&y).atan2((*p - middle).dot(&x));
        ring.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
        let twice: Vec3 = (0..ring.len())
            .map(|k| (ring[k] - middle).cross(&(ring[(k + 1) % ring.len()] - middle)))
            .fold(Vec3::new(0.0, 0.0, 0.0), |a, v| a + v);
        area += 0.5 * twice.length();
        volume += 0.5 * twice.length() * d[s] / 3.0;
    }
    for (i, (p, on)) in corners.iter().enumerate() {
        for (q, other) in &corners[i + 1..] {
            let shared: Vec<usize> = on.iter().copied().filter(|s| other.contains(s)).collect();
            if let [s, t] = shared[..] {
                let cos = planes[s].0.dot(&planes[t].0).clamp(-1.0, 1.0);
                turning += (*p - *q).length() * cos.acos() / 2.0;
            }
        }
    }
    volume + area * r + turning * r * r + 4.0 / 3.0 * PI * r.powi(3)
}

/// A cube of side `2 half` about the origin.
fn block(half: f64) -> BRep {
    let t = Transform3::translation(-half, -half, -half);
    let t = t.compose(&Transform3::scale_uniform(2.0 * half));
    BRep::unit_cube().unwrap().transform(&t).unwrap()
}

/// The planes' solid, cut from a block.
fn solid(planes: &[Plane]) -> BRep {
    const REACH: f64 = 60.0;
    let mut body = block(30.0);
    for (n, d) in planes {
        // The slab beyond the plane: its near face z = 0 turned to `n`.
        let polar = n.z.clamp(-1.0, 1.0).acos();
        let turn = Transform3::rotation_z(n.y.atan2(n.x)).compose(&Transform3::rotation_y(polar));
        let slab = block(REACH)
            .transform(&Transform3::translation(0.0, 0.0, REACH))
            .unwrap()
            .transform(&turn)
            .unwrap()
            .transform(&Transform3::translation(n.x * d, n.y * d, n.z * d))
            .unwrap();
        body = boolean(BoolOperation::Subtraction, body, slab, None).unwrap();
    }
    body
}

fn all_edges(body: &BRep, r: f64) -> Vec<FilletSpec> {
    body.edges
        .keys()
        .map(|edge| FilletSpec {
            edge,
            radius: FilletRadius::Constant(r),
        })
        .collect()
}

fn on_the_ball() -> FilletOptions {
    FilletOptions {
        corner_cap: CornerCapPreference {
            construction: CornerConstruction::RollingBall,
            strict: true,
        },
        ..FilletOptions::default()
    }
}

fn check(what: &str, body: &BRep, want: f64) {
    let issues = body.validate_all();
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let volume = body_volume(body).unwrap();
    assert!(
        ((volume - want) / want).abs() < 1e-8,
        "{what}: volume {volume}, exact {want}"
    );
}

fn serves(name: &str, planes: &[Plane], r: f64, ridges: usize) {
    let _tol = Tolerance::default();
    let want = rounded_volume(planes, r);
    let drawn = solid(planes);
    let turn = Transform3::rotation_x(0.7)
        .compose(&Transform3::rotation_y(-1.1))
        .compose(&Transform3::rotation_z(2.3));
    let turned = drawn.transform(&turn).unwrap();
    for (how, body) in [("as drawn", &drawn), ("turned", &turned)] {
        let what = format!("{name} {how}");
        let served = fillet_edges(body, &all_edges(body, r), &on_the_ball(), None)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        check(&what, &served.brep, want);
        let rolled = served
            .corner_patches
            .iter()
            .filter(|p| p.method == CornerMethod::RollingBallRidge)
            .count();
        assert_eq!(rolled, ridges, "{what}: ridges");
    }
    let half = 25.0;
    let hollow = boolean(BoolOperation::Subtraction, block(half), drawn, None).unwrap();
    let inner: Vec<FilletSpec> = all_edges(&hollow, r)
        .into_iter()
        .filter(|s| {
            let c = hollow.edges[s.edge].curve.as_ref().unwrap();
            let p = popkern_core::geometry::curve::CurveEval::point_at(
                &c.geometry,
                0.5 * (c.t_start + c.t_end),
            );
            p.distance_to(&O) < half - 1.0
        })
        .collect();
    let what = format!("{name} as a cavity");
    let served = fillet_edges(&hollow, &inner, &on_the_ball(), None)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check(&what, &served.brep, (2.0 * half).powi(3) - want);
}

const RECTANGLE: [[f64; 3]; 4] = [
    [12.0, 0.0, 10.0],
    [0.0, 12.0, 6.0],
    [-12.0, 0.0, 10.0],
    [0.0, -12.0, 6.0],
];

const FLAT: [[f64; 3]; 4] = [
    [4.0, 0.0, 10.0],
    [0.0, 4.0, 6.0],
    [-4.0, 0.0, 10.0],
    [0.0, -4.0, 6.0],
];

#[test]
fn a_pyramid_on_a_rectangle() {
    serves("rectangle", &cone(12.0, &RECTANGLE), 1.5, 1);
}

#[test]
fn a_pyramid_on_a_square_holds_one_ball() {
    let square = [
        [12.0, 0.0, 10.0],
        [0.0, 12.0, 10.0],
        [-12.0, 0.0, 10.0],
        [0.0, -12.0, 10.0],
    ];
    serves("square", &cone(12.0, &square), 1.0, 0);
}

#[test]
fn a_flat_pyramid() {
    serves("flat", &cone(4.0, &FLAT), 0.5, 1);
}

#[test]
fn an_irregular_pyramid_of_four_faces() {
    let kite = [
        [1.0, 0.2, 0.8],
        [-0.1, 1.0, 0.5],
        [-1.0, 0.1, 0.9],
        [0.1, -1.0, 0.6],
    ];
    serves("kite", &cone(9.0, &kite), 0.6, 1);
}

#[test]
fn an_irregular_pyramid_of_five_faces() {
    let five = [
        [1.0, 0.1, 0.8],
        [0.3, 1.0, 0.5],
        [-0.9, 0.6, 0.7],
        [-0.8, -0.7, 0.9],
        [0.4, -1.0, 0.6],
    ];
    serves("five", &cone(9.0, &five), 0.6, 2);
}

/// One face touches three balls: its rail turns at the middle one.
#[test]
fn a_stretched_pyramid_of_six_faces() {
    let six = [
        [1.0, 0.0, 0.5],
        [0.7, 0.7, 0.5],
        [-0.7, 0.7, 0.8],
        [-1.0, -0.2, 0.5],
        [-0.7, -0.7, 0.8],
        [0.7, -0.7, 1.0],
    ];
    serves("six", &cone(9.0, &six), 0.6, 3);
    // A small round: one rail's far end is moved onto another corner.
    serves("six, small", &cone(9.0, &six), 0.1, 3);
}

/// By default the KP20 cap comes first; where it bends past the fairness
/// bound the ball does, not a fitted cap. The fitted caps of this pyramid
/// (brep-bench fillet/rectangular-pyramid-all-edges) cut its corners back
/// to a body 7% short, or left their faces and declined.
///
/// Every size takes the same caps, which leave up to 0.15% more than the
/// ball. While the corner's matching bands were lengths (`corner_bands`),
/// the drawing in metres had the ball everywhere and the one in
/// millimetres fitted caps 7.2, 0.3 and 5.4% short (PK-1450).
#[test]
fn the_default_corners_lose_no_more_than_the_ball() {
    for (slopes, h, r) in [
        (RECTANGLE, 12.0, 1.5),
        (RECTANGLE, 12.0, 0.5),
        (FLAT, 4.0, 0.5),
    ] {
        let planes = cone(h, &slopes);
        let drawn = solid(&planes);
        let ball = rounded_volume(&planes, r);
        let excess = |size: f64| {
            let body = drawn.transform(&Transform3::scale_uniform(size)).unwrap();
            let served = fillet_edges(
                &body,
                &all_edges(&body, r * size),
                &FilletOptions::default(),
                None,
            )
            .unwrap();
            let issues = served.brep.validate_all();
            assert!(issues.is_empty(), "h {h} r {r} at {size}: {issues:?}");
            (body_volume(&served.brep).unwrap() / size.powi(3) - ball) / ball
        };
        let (metres, millimetres) = (excess(1.0), excess(0.001));
        assert!(
            (-1e-8..2e-3).contains(&metres),
            "h {h} r {r}: {metres:.3e} beyond the ball"
        );
        assert!(
            (metres - millimetres).abs() < 1e-6,
            "h {h} r {r}: {metres:.3e} in metres, {millimetres:.3e} in millimetres"
        );
    }
}
