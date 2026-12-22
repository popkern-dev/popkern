//! A trimmed NURBS face's volume and area against closed forms
//! (PK-1455): read over its trims, not the measuring mesh's chords.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{NurbsCurve, Point3, Transform3, Vec3, surface::SurfaceGeometry};
use popkern_core::topology::BRep;
use popkern_measure::{body_volume, face_area};
use popkern_sweep::{SweepProfile, revolve};
use std::f64::consts::PI;

/// The solid `r² ≤ z ≤ 1`: one NURBS wall whose pole is its apex, under
/// a flat disc.
fn paraboloid() -> BRep {
    // The parabola, the rim's radius and the axis, a quadratic span each.
    let points = [
        (0.0, 0.0),
        (0.5, 0.0),
        (1.0, 1.0),
        (0.5, 1.0),
        (0.0, 1.0),
        (0.0, 0.5),
        (0.0, 0.0),
    ];
    let profile = SweepProfile::Wire(NurbsCurve {
        control_points: points.map(|(r, z)| Point3::new(r, 0.0, z)).to_vec(),
        weights: vec![1.0; 7],
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
        degree: 2,
    });
    revolve(
        &profile,
        &Point3::new(0.0, 0.0, 0.0),
        &Vec3::new(0.0, 0.0, 1.0),
        2.0 * PI,
        None,
    )
    .expect("paraboloid")
    .brep
}

/// The area of a body's NURBS faces: the paraboloid's wall and its disc.
fn wall_area(body: &BRep) -> f64 {
    body.faces
        .iter()
        .filter(|(_, f)| {
            f.surface
                .as_ref()
                .is_some_and(|s| matches!(s.geometry, SurfaceGeometry::Nurbs(_)))
        })
        .map(|(h, _)| face_area(body, h).expect("area"))
        .sum()
}

#[test]
fn a_paraboloid_cut_aslant_reads_its_closed_forms() {
    let body = paraboloid();
    let (volume, wall) = (
        body_volume(&body).expect("volume"),
        PI / 6.0 * (5.0 * 5.0_f64.sqrt() - 1.0) + PI,
    );
    assert!((volume - 0.5 * PI).abs() < 1e-10, "whole {volume}");
    let whole = wall_area(&body);
    assert!((whole - wall).abs() < 1e-10, "walls {whole} vs {wall}");
    // Below z = a + b x the plane cuts r² ≤ z in a paraboloid segment
    // over the disc of radius² a + b²/4.
    for (a, b) in [(0.5_f64, 0.3_f64), (0.2, 0.05), (0.05, -0.35)] {
        // A block of side 4 whose top lies on the plane.
        let block = BRep::unit_cube()
            .and_then(|c| c.transform(&Transform3::translation(-0.5, -0.5, -1.0)))
            .and_then(|c| c.transform(&Transform3::scale_uniform(4.0)))
            .and_then(|c| c.transform(&Transform3::rotation_y(-b.atan())))
            .and_then(|c| c.transform(&Transform3::translation(0.0, 0.0, a)))
            .expect("block");
        let cut = |op| boolean(op, body.clone(), block.clone(), None).expect("cut");
        let (below, above) = (
            cut(BoolOperation::Intersection),
            cut(BoolOperation::Subtraction),
        );
        let want = 0.5 * PI * (a + 0.25 * b * b).powi(2);
        let (vb, va) = (
            body_volume(&below).expect("below"),
            body_volume(&above).expect("above"),
        );
        assert!((vb - want).abs() < 1e-8, "below {a} {b}: {vb} vs {want}");
        assert!(
            (va + want - 0.5 * PI).abs() < 1e-8,
            "above {a} {b}: {va} vs {}",
            0.5 * PI - want
        );
        let walls = wall_area(&below) + wall_area(&above);
        assert!(
            (walls - wall).abs() < 3e-8,
            "walls {a} {b}: {walls} vs {wall}"
        );
    }
}
