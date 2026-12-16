//! A sphere drilled across and along its pole axis (PK-937, PK-940,
//! PK-944), under every turn of the bore.
//!
//! It pinned graph-merge, the cellular path's retired fallback (plan
//! Stage 7d), through 395 turns; the cellular stage now serves every
//! one, with no decline recorded.
//!
//! A bore along the pole axis cuts two latitude rims, which the
//! seam meridian and the chart's own seam split into pieces. The exact
//! rim pass re-spells each piece as an arc anchored at the curve's
//! ends, and those sat 4e-10 (2e-9 in angle) from the vertices they
//! meet: on a piece whose forward half-edge runs its curve backward,
//! the vertex anchoring missed and the rim's pcurve stopped short of
//! the seam meridian's, so the face's parameter-space boundary did not
//! close and the sphere area came out 3.4e-10 off under rotation_z(0.7)
//! and 1e-10 under rotation_y(-0.4) (PK-944).

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_measure::face_area;

const PI: f64 = std::f64::consts::PI;

fn rotations() -> Vec<(&'static str, Transform3)> {
    vec![
        ("unrotated", Transform3::identity()),
        ("z 0.7", Transform3::rotation_z(0.7)),
        ("x 1.1", Transform3::rotation_x(1.1)),
        ("y -0.4", Transform3::rotation_y(-0.4)),
        (
            "mixed",
            Transform3::rotation_x(0.3)
                .compose(&Transform3::rotation_y(1.9))
                .compose(&Transform3::rotation_z(-2.2)),
        ),
    ]
}

#[test]
fn a_sphere_drilled_across_and_along_its_pole_axis_serves_every_turn() {
    let decisions = popkern_core::decision::Recording::start();
    let tol = Tolerance::default();
    // Two caps of height 0.5 - sqrt(0.21) leave the radius-0.5 sphere.
    let want = PI - 2.0 * 2.0 * PI * 0.5 * (0.5 - 0.21_f64.sqrt());
    // The bore turns about the sphere's pole axis: across it, at turn 0
    // on the sphere's seam meridian (63 turns); along it, only the
    // bore's own seam moves (16 turns).
    let across = (0..63).map(|k| {
        let turn = 0.1 * f64::from(k);
        let tilt = Transform3::rotation_z(turn).compose(&Transform3::rotation_y(PI / 2.0));
        (format!("across, turn {turn:.1}"), tilt)
    });
    let along = (0..16).map(|k| {
        let turn = 0.1 * f64::from(k);
        (
            format!("along, turn {turn:.1}"),
            Transform3::rotation_z(turn),
        )
    });
    for (turn, tilt) in across.chain(along) {
        for (name, r) in rotations() {
            let ball = BRep::sphere(0.5, tol)
                .and_then(|s| s.transform(&r))
                .expect("sphere");
            let bore = BRep::cylinder(0.2, 2.0, tol)
                .and_then(|c| c.transform(&Transform3::translation(0.0, 0.0, -1.0)))
                .and_then(|c| c.transform(&tilt))
                .and_then(|c| c.transform(&r))
                .expect("bore");
            let drilled = boolean(BoolOperation::Subtraction, ball, bore, tol, None)
                .unwrap_or_else(|e| panic!("{turn}, {name}: {e}"));
            drilled
                .validate()
                .unwrap_or_else(|e| panic!("{turn}, {name}: invalid: {e:?}"));
            let got: f64 = drilled
                .faces
                .iter()
                .filter(|(_, f)| {
                    f.surface
                        .as_ref()
                        .is_some_and(|s| matches!(s.geometry, SurfaceGeometry::Sphere { .. }))
                })
                .map(|(h, _)| face_area(&drilled, h, &tol).expect("area"))
                .sum();
            assert!(
                (got - want).abs() < 1e-10 * want,
                "{turn}, {name}: drilled sphere {got} vs {want}"
            );
        }
    }
    let declines = popkern_bool::decision::BoolDecision::merge_fallbacks(&decisions.log());
    assert!(
        declines.is_empty(),
        "the cellular stage serves every case: {declines:?}"
    );
}
