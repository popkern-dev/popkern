//! A body whose whole skin lies on the other's: a plug in a cavity of its own
//! shape, and one lump of a body of two. No curve is met in, and no point of
//! the skin says which side the other lies on.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::BRep;
use popkern_measure::body_volume;

/// A block of `size` a side about the origin.
fn block(size: f64) -> BRep {
    let h = 0.5 * size;
    let at = |x: f64, y: f64| Point3::new(x * h, y * h, -h);
    let base = [at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)];
    BRep::prism(&base, Vec3::Z, size).expect("a block")
}

/// `body` turned about a leaning axis.
fn turned(body: BRep, by: f64) -> BRep {
    let axis = Vec3::new(1.0, 0.7, 0.3);
    let turn =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), axis, by).expect("axis");
    body.transform(&turn).expect("turns")
}

/// The plugs, each twice: as the cavity was cut and, where it is round, with
/// its seam elsewhere.
fn plugs() -> Vec<(&'static str, BRep, BRep)> {
    let ball = || BRep::sphere(0.6).expect("a ball");
    let rod = || {
        let up = Transform3::translation(0.0, 0.0, -0.5);
        BRep::cylinder(0.4, 1.0)
            .expect("a rod")
            .transform(&up)
            .expect("moves")
    };
    let ring = || BRep::torus(0.6, 0.2).expect("a ring");
    let about = |b: BRep| b.transform(&Transform3::rotation_z(1.1)).expect("turns");
    vec![
        ("block", block(1.0), block(1.0)),
        (
            "block turned",
            turned(block(1.0), 0.4),
            turned(block(1.0), 0.4),
        ),
        ("ball", ball(), ball()),
        ("ball, its seam elsewhere", ball(), turned(ball(), 0.9)),
        ("rod", rod(), rod()),
        ("rod, its seam elsewhere", rod(), about(rod())),
        ("ring", ring(), ring()),
        ("ring, its seam elsewhere", ring(), about(ring())),
    ]
}

/// The volumes of A∪B, A∩B, A−B and B−A, or why each was refused.
fn volumes(a: &BRep, b: &BRep) -> [Result<f64, String>; 4] {
    let of = |op, x: &BRep, y: &BRep| {
        let r = boolean(op, x.clone(), y.clone()).map_err(|e| e.to_string())?;
        let v = body_volume(&r).map_err(|e| e.to_string())?;
        match r.validate_all().first() {
            Some(defect) => Err(defect.to_string()),
            None => Ok(v),
        }
    };
    [
        of(BoolOperation::Union, a, b),
        of(BoolOperation::Intersection, a, b),
        of(BoolOperation::Subtraction, a, b),
        of(BoolOperation::Subtraction, b, a),
    ]
}

fn check(name: &str, got: [Result<f64, String>; 4], want: [f64; 4], wrong: &mut Vec<String>) {
    for ((what, got), want) in ["A∪B", "A∩B", "A−B", "B−A"].iter().zip(got).zip(want) {
        match got {
            Ok(v) if (v - want).abs() < 1e-6 => {}
            other => wrong.push(format!("{name} {what}: {other:?}, not {want}")),
        }
    }
}

#[test]
fn a_plug_fills_the_cavity_cut_by_it() {
    let mut wrong = Vec::new();
    for (name, cutter, plug) in plugs() {
        let plug_volume = body_volume(&plug).expect("a volume");
        let hollow = boolean(BoolOperation::Subtraction, block(3.0), cutter).expect("hollow");
        let rest = 27.0 - plug_volume;
        check(
            name,
            volumes(&hollow, &plug),
            [27.0, 0.0, rest, plug_volume],
            &mut wrong,
        );
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_lump_of_a_body_of_two_is_its_own() {
    let mut wrong = Vec::new();
    let far = block(1.0)
        .transform(&Transform3::translation(4.0, 0.0, 0.0))
        .expect("moves");
    for (name, lump, again) in plugs() {
        let v = body_volume(&lump).expect("a volume");
        let two = boolean(BoolOperation::Union, lump, far.clone()).expect("two lumps");
        check(
            name,
            volumes(&two, &again),
            [v + 1.0, v, 1.0, 0.0],
            &mut wrong,
        );
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A lump, or a cavity, no cut comes near stays. Recorded failing state: a
/// whole ball was lost, its outline up the seam and back read as enclosing
/// nothing: 0.905 short, or as much over where it was a hole.
#[test]
fn a_lump_or_a_hole_the_cut_does_not_reach_stays() {
    let mut wrong = Vec::new();
    let moved = |b: BRep, x: f64, y: f64, z: f64| {
        b.transform(&Transform3::translation(x, y, z))
            .expect("moves")
    };
    for (name, lump, _) in plugs() {
        let v = body_volume(&lump).expect("a volume");
        let beside = moved(block(2.0), 5.0, 0.0, 0.0);
        let two = boolean(BoolOperation::Union, lump.clone(), beside).expect("two lumps");
        let cutter = moved(block(2.0), 6.0, 0.3, 0.2);
        let shared = 1.7 * 1.8;
        let want = [16.0 + v - shared, shared, 8.0 + v - shared, 8.0 - shared];
        check(name, volumes(&two, &cutter), want, &mut wrong);

        let hollow = boolean(BoolOperation::Subtraction, block(4.0), lump).expect("hollow");
        let cutter = moved(block(1.8), 2.0, 1.0, 1.7);
        let shared = 0.9 * 1.8 * 1.2;
        let cube = 1.8_f64.powi(3);
        let want = [
            64.0 - v + cube - shared,
            shared,
            64.0 - v - shared,
            cube - shared,
        ];
        check(name, volumes(&hollow, &cutter), want, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
