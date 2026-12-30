use super::*;
use popkern_core::geometry::Vec3;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::curve_account::{CurveAccount, CurveMethod};
use popkern_core::topology::BRep;
use std::f64::consts::{PI, TAU};

/// The rim a unit ball cuts out of the plane `depth` below its top.
const DEPTH: f64 = 5e-9;

fn rim() -> f64 {
    (DEPTH * (2.0 - DEPTH)).sqrt()
}

/// The part of the rim between two angles.
fn arc(from: f64, to: f64) -> CurveOnSurface {
    let circle = CurveGeometry::Circle {
        center: Point3::new(0.0, 0.0, 1.0 - DEPTH),
        normal: Vec3::new(0.0, 0.0, 1.0),
        radius: rim(),
    };
    let curve = circle.to_nurbs_in_range((from, to));
    CurveOnSurface {
        curve_uv1: curve.clone(),
        curve_uv2: curve.clone(),
        curve_3d: curve,
        is_closed: false,
        account: CurveAccount::exact(CurveMethod::Conic, false),
    }
}

/// How many of `pieces` of the rim stay.
fn left(pieces: Vec<CurveOnSurface>, reach: f64) -> usize {
    let ball = BRep::sphere(1.0).expect("ball");
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let corners = [at(-2.0, -2.0), at(2.0, -2.0), at(2.0, 2.0), at(-2.0, 2.0)];
    let block = BRep::prism(&corners, Vec3::new(0.0, 0.0, 1.0), 1.0 - DEPTH).expect("block");
    let top = block.faces.iter().find(|(_, f)| {
        let s = &f.surface.as_ref().expect("a surface").geometry;
        let foot = s.closest_point(&Point3::new(0.0, 0.0, 3.0));
        foot.is_some_and(|(u, v)| {
            let p = s.point_at(u, v);
            p.x.abs() < 0.1 && p.y.abs() < 0.1 && p.z > 0.5
        })
    });
    let sides = [
        Side::of(&ball, ball.faces.keys().next().expect("a face")).expect("a side"),
        Side::of(&block, top.expect("a top").0).expect("a side"),
    ];
    let curves: Vec<&CurveOnSurface> = pieces.iter().collect();
    let kept = |c: &CurveOnSurface| Trimmed {
        kept: vec![c.clone()],
    };
    let mut kept: Vec<Trimmed> = pieces.iter().map(kept).collect();
    drop_shallow_lenses((&mut kept, &curves), sides, reach);
    kept.iter().map(|t| t.kept.len()).sum()
}

/// One curve found twice, either way along, is one curve. Recorded failing
/// state: both went, and every thread cut to a flat end declined.
#[test]
fn one_of_two_copies_stays() {
    assert_eq!(left(vec![arc(0.0, PI), arc(0.0, PI)], 1e-8), 1);
    assert_eq!(left(vec![arc(0.0, PI), arc(PI, 0.0)], 1e-8), 1);
    assert_eq!(left(vec![arc(0.0, PI); 3], 1e-8), 1);
}

/// Both halves of a rim about a cap within the resolution go, and a cap
/// deeper than it keeps both.
#[test]
fn the_two_arms_of_a_shallow_overlap_go() {
    let halves = || vec![arc(0.0, PI), arc(PI, TAU)];
    assert_eq!(left(halves(), 1e-8), 0);
    assert_eq!(left(halves(), 1e-9), 2);
}

/// Arms nearer each other than the reach are still two: they cross the faces
/// opposite ways.
#[test]
fn arms_within_reach_of_each_other_are_no_copies() {
    assert_eq!(left(vec![arc(0.0, PI), arc(PI, TAU)], 1.5 * rim()), 0);
}
