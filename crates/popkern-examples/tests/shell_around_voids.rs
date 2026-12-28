//! Hollowing a solid that has a void in it (PK-1326): the box's wall, and the
//! void's own wall standing free in the cavity, each a solid. All four skins
//! were filed under one, and Euler's formula declined the result.

use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::{BRep, BodyKind, FaceHandle};
use popkern_measure::region_volumes;
use popkern_shell::{ShellDirection, ShellOptions, shell};
use std::f64::consts::PI;

const T: f64 = 0.9;

fn ball(r: f64) -> f64 {
    4.0 / 3.0 * PI * r.powi(3)
}

/// A box 20 x 20 x 10 with a ball of radius 3 taken out of its middle.
fn hollow_box(place: &Transform3) -> BRep {
    let at = |z| {
        [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)]
            .map(|(x, y)| Point3::new(x, y, z))
    };
    let box_ = BRep::polygon_frustum(&at(0.0), &at(10.0)).expect("box");
    let void = BRep::sphere(3.0)
        .and_then(|s| s.transform(&Transform3::translation(0.0, 0.0, 5.0)))
        .expect("ball");
    popkern_bool::boolean(popkern_bool::BoolOperation::Subtraction, box_, void)
        .and_then(|b| b.transform(place).map_err(Into::into))
        .expect("a box with a void")
}

fn places() -> [Transform3; 2] {
    let turned =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.7, 0.3), 0.6);
    [Transform3::identity(), turned.expect("axis")]
}

/// The solids of `body` hollowed, their volumes from the least.
fn walls(body: &BRep, direction: ShellDirection, open: &[FaceHandle]) -> Vec<f64> {
    let made = shell(body, T, direction, open, &[], &ShellOptions::default()).expect("a shell");
    let found = made.brep.validate_all();
    assert!(found.is_empty(), "{found:?}");
    assert_eq!(made.brep.body_kind(), BodyKind::Solid);
    let measured = region_volumes(&made.brep).expect("volumes");
    let mut volumes: Vec<f64> = measured.into_iter().map(|v| v.1).collect();
    volumes.sort_by(f64::total_cmp);
    volumes
}

fn near(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{got:?} for {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-6 * w, "{got:?} for {want:?}");
    }
}

#[test]
fn a_hollowed_box_with_a_void_is_two_walls() {
    let cavity = (20.0 - 2.0 * T).powi(2) * (10.0 - 2.0 * T);
    let want = [ball(3.0 + T) - ball(3.0), 4000.0 - cavity];
    for place in places() {
        near(
            &walls(&hollow_box(&place), ShellDirection::Inward, &[]),
            &want,
        );
    }
}

#[test]
fn opened_at_the_top_the_void_s_wall_still_stands_free() {
    let cavity = (20.0 - 2.0 * T).powi(2) * (10.0 - T);
    let want = [ball(3.0 + T) - ball(3.0), 4000.0 - cavity];
    for place in places() {
        let body = hollow_box(&place);
        let middle = place.apply_point(&Point3::new(0.0, 0.0, 10.0));
        let top = body.faces.iter().find(|(_, f)| {
            let on = f.surface.as_ref().map(|s| &s.geometry);
            on.is_some_and(|s| {
                use popkern_core::geometry::surface::SurfaceEval;
                s.is_plane()
                    && s.closest_point(&middle)
                        .is_some_and(|(u, v)| s.point_at(u, v).distance_to(&middle) < 1e-9)
            })
        });
        let top = top.expect("the top").0;
        near(&walls(&body, ShellDirection::Inward, &[top]), &want);
    }
}

#[test]
fn walled_outward_the_void_s_wall_grows_into_it() {
    for place in places() {
        let got = walls(&hollow_box(&place), ShellDirection::Outward, &[]);
        assert_eq!(got.len(), 2, "{got:?}");
        near(&got[..1], &[ball(3.0) - ball(3.0 - T)]);
    }
}
