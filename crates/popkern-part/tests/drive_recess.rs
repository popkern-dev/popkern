//! Screw drive recesses (PK-1414): what each style removes, against
//! closed forms or an integral of the driver point's own definition. Where
//! a recess goes is `drive_recess_placement.rs`.
#![allow(clippy::result_large_err)]

use std::f64::consts::{PI, TAU};

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_part::Part;
use popkern_part::fastener::{DriveRecessOptions, DriveSpec, DriveStyle};
use popkern_part::prelude::*;

const DOWN: Vec3 = Vec3 {
    x: 0.0,
    y: 0.0,
    z: -1.0,
};

fn plate() -> Part {
    Profile::on(Plane::XY)
        .rect(60.0, 60.0)
        .extrude(30.0)
        .expect("plate")
}

fn top() -> Point3 {
    Point3::new(0.0, 0.0, 30.0)
}

fn ball(r: f64) -> Part {
    let tol = Tolerance::default();
    Part::from_brep(BRep::sphere(r, tol).expect("ball"), tol, "ball").expect("ball")
}

fn volume(part: &Part) -> f64 {
    popkern_measure::body_volume(part.brep(), &part.tolerance()).expect("volume")
}

fn removed(host: &Part, spec: &DriveSpec, options: &DriveRecessOptions) -> f64 {
    let cut = host
        .drive_recess(spec, top(), DOWN, options)
        .unwrap_or_else(|e| panic!("{spec:?}: {e}"));
    volume(host) - volume(&cut.assert_watertight().expect("watertight"))
}

fn deep(depth: f64, clearance: f64) -> DriveRecessOptions {
    DriveRecessOptions {
        depth: Some(depth),
        clearance,
        angle: 0.0,
    }
}

/// Area of `n` lobes of radius `l` reaching `a` across, joined by tangent
/// flutes reaching `b` across: the polygon of the arcs' centres, less the
/// flutes' sectors in it, plus the lobes' sectors outside it.
fn lobed_area(n: f64, a: f64, b: f64, l: f64, grow: f64) -> f64 {
    let (ca, half) = (a / 2.0 - l, PI / n);
    // The flute radius that makes the circles touch, by bisection.
    let gap = |f: f64| {
        let cb = b / 2.0 + f;
        (ca * ca + cb * cb - 2.0 * ca * cb * half.cos()).sqrt() - l - f
    };
    let (mut lo, mut hi) = (1e-6, 100.0 * a);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if gap(mid) * gap(lo) > 0.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    let f = 0.5 * (lo + hi);
    let (cb, side) = (b / 2.0 + f, l + f);
    let at_lobe = ((ca * ca + side * side - cb * cb) / (2.0 * ca * side)).acos();
    let at_flute = PI - half - at_lobe;
    let (l, f) = (l + grow, f - grow);
    n * (ca * cb * half.sin() - f * f * at_flute + l * l * (PI - at_lobe))
}

/// The straight-walled styles remove their section times their depth,
/// with a clearance and without.
#[test]
fn straight_drives_remove_their_section_times_their_depth() {
    let polygon = |s: f64, n: f64| n * (s / 2.0).powi(2) * (PI / n).tan();
    // A star of m n-gons: its tips and notches, 2mn triangles.
    let star = |s: f64, n: f64, m: f64| {
        let step = PI / (n * m);
        let tip = s / 2.0 / (PI / n).cos();
        let notch = s / 2.0 / (PI / n - step).cos();
        n * m * tip * notch * step.sin()
    };
    let torx = DriveSpec::parse("T25").expect("T25").in_length_unit(1.0);
    let host = plate();
    let depth = 2.5;
    for c in [0.0, 0.1] {
        let g = 2.0 * c;
        let cases = [
            (
                DriveSpec::parse("H5").expect("H5").in_length_unit(1.0),
                polygon(5.0 + g, 6.0),
            ),
            (
                DriveSpec::parse("SQ2").expect("SQ2").in_length_unit(1.0),
                (2.86 + g) * (2.86 + g),
            ),
            (
                DriveSpec::parse("SL1.0x5.5")
                    .expect("slot")
                    .in_length_unit(1.0),
                (5.5 + g) * (1.0 + g),
            ),
            // The height is one and a half inscribed diameters.
            (
                DriveSpec::parse("TA27").expect("TA27").in_length_unit(1.0),
                polygon(1.8 + g, 3.0),
            ),
            (
                DriveSpec::new(DriveStyle::DoubleHex, 5.0).with_millimetre(1.0),
                star(5.0 + g, 6.0, 2.0),
            ),
            (
                DriveSpec::new(DriveStyle::TripleSquare, 5.0).with_millimetre(1.0),
                star(5.0 + g, 4.0, 3.0),
            ),
            (torx, lobed_area(6.0, 4.5, 3.25, 0.36, c)),
            (
                DriveSpec::new(DriveStyle::Spanner, 5.0)
                    .with_millimetre(1.0)
                    .with_width(2.0),
                2.0 * PI * (1.0 + c).powi(2),
            ),
        ];
        for (spec, area) in cases {
            let got = removed(&host, &spec, &deep(depth, c));
            assert!(
                (got - area * depth).abs() < 2e-4,
                "{spec:?} at clearance {c}: {got} for {}",
                area * depth
            );
        }
    }
}

/// Slots set off the centre: each arm's rectangle, less where it overlaps
/// the next, plus the corner between them.
#[test]
fn offset_wings_remove_their_arms() {
    let host = plate();
    // Four arms w wide from the middle to 2.5: 4 (2.5 w), no overlap.
    let torq = DriveSpec::new(DriveStyle::TorqSet, 5.0)
        .with_millimetre(1.0)
        .with_width(1.0);
    assert!((removed(&host, &torq, &deep(2.0, 0.0)) - 20.0).abs() < 1e-6);
    // Three: each gains the triangle between its left wall and the next
    // arm's right wall, w² / (2 √3).
    let tri = DriveSpec::new(DriveStyle::TriWing, 5.0)
        .with_millimetre(1.0)
        .with_width(1.0);
    let area = 3.0 * (2.5 + 0.5 / 3.0_f64.sqrt());
    assert!((removed(&host, &tri, &deep(2.0, 0.0)) - 2.0 * area).abs() < 1e-6);
}

/// A pin left standing: the section's volume less the pin's.
#[test]
fn a_security_drive_keeps_its_pin() {
    let host = plate();
    let plain = DriveSpec::new(DriveStyle::Hex, 5.0).with_millimetre(1.0);
    let cut = host
        .drive_recess(&plain.with_pin(), top(), DOWN, &deep(4.0, 0.0))
        .expect("cut");
    let pin = removed(&host, &plain, &deep(4.0, 0.0)) - (volume(&host) - volume(&cut));
    assert!((pin - PI * 0.75 * 0.75 * 3.0).abs() < 1e-5, "{pin}");
    // Its top is a quarter of the depth under the surface.
    let tops = cut
        .brep()
        .vertices
        .iter()
        .filter(|(_, v)| (v.position.z - 29.0).abs() < 1e-9)
        .count();
    assert!(tops > 0, "the pin's rim stands at z = 29");
}

/// A cross point's published dimensions (ISO 8764-1, largest point).
struct Point {
    b: f64,
    e: f64,
    g: f64,
    root: f64,
    tilt: f64,
    blade: f64,
}

/// Volume of the point under the plane `depth` above its tip, from its
/// definition alone: along a ray in each slice the material ends at the
/// cones, the blade or the flute, whichever is nearest.
fn point_volume(p: &Point, depth: f64) -> f64 {
    let rad = f64::to_radians;
    let (wing, tip) = (rad(26.5).tan(), rad(19.0).tan());
    let (flat, flank) = (rad(p.root / 2.0).tan(), rad(46.0).tan());
    let (cos, sin) = (rad(p.tilt).cos(), rad(p.tilt).sin());
    let corner = p.e / 2.0 / flat;
    let flank_at = corner - p.e / 2.0 / flank;
    let tip_height = p.g / 2.0 * tip;
    let reach = |w: f64, toward: f64| {
        let cone = if w < 0.0 {
            (w + tip_height) / tip
        } else {
            p.g / 2.0 + w * wing
        };
        // In the flute's axes x = (d - b/2) cos - w sin, y across; its
        // walls are x = y / flat and x = flank_at + y / flank.
        let (d, y) = (toward.cos(), toward.sin().abs());
        let enter = |at: f64, slope: f64| {
            let run = d * cos - y / slope;
            let start = at + p.b / 2.0 * cos + w * sin;
            if run <= 0.0 {
                f64::INFINITY
            } else {
                start / run
            }
        };
        cone.min(p.blade / 2.0)
            .min(enter(0.0, flat).max(enter(flank_at, flank)))
    };
    let (slices, rays) = (2000, 4000);
    let (dz, da) = (depth / f64::from(slices), PI / 4.0 / f64::from(rays));
    let mut sum = 0.0;
    for i in 0..slices {
        let w = (f64::from(i) + 0.5) * dz - tip_height;
        for j in 0..rays {
            sum += reach(w, (f64::from(j) + 0.5) * da).powi(2);
        }
    }
    // Eight half-quadrants of r² / 2.
    4.0 * sum * dz * da
}

/// Phillips recesses remove their driver point.
#[test]
fn phillips_recesses_remove_the_published_point() {
    let host = plate();
    for (name, depth, p) in [
        (
            "PH1",
            1.9,
            Point {
                b: 1.03,
                e: 0.49,
                g: 1.30,
                root: 138.0,
                tilt: 7.0,
                blade: 4.5,
            },
        ),
        (
            "PH2",
            2.6,
            Point {
                b: 1.56,
                e: 1.08,
                g: 2.31,
                root: 140.0,
                tilt: 5.75,
                blade: 6.0,
            },
        ),
        (
            "PH3",
            3.1,
            Point {
                b: 2.52,
                e: 2.07,
                g: 3.84,
                root: 146.0,
                tilt: 5.75,
                blade: 8.0,
            },
        ),
        // Past the cones, into the blade's own diameter.
        (
            "PH4",
            6.5,
            Point {
                b: 3.60,
                e: 2.71,
                g: 5.11,
                root: 153.0,
                tilt: 7.0,
                blade: 10.0,
            },
        ),
    ] {
        let spec = DriveSpec::parse(name).expect(name).in_length_unit(1.0);
        let got = removed(&host, &spec, &deep(depth, 0.0));
        let expected = point_volume(&p, depth);
        assert!(
            (got - expected).abs() < 2e-4 * expected,
            "{name}: {got} for {expected}"
        );
    }
}

/// Every style at its own depth cuts a flat face and a ball's top alike,
/// the ball losing less where it falls away from the recess's rim; the
/// ball's centre on the bit's axis is the domed screw head's case.
#[test]
fn every_style_cuts_a_flat_and_a_dome() {
    let (host, dome) = (plate(), ball(9.0));
    let mut specs: Vec<DriveSpec> = DriveStyle::ALL
        .iter()
        .map(|&s| DriveSpec::new(s, 4.0).with_millimetre(1.0))
        .collect();
    for name in ["PH0", "PZ2", "TR25"] {
        specs.push(DriveSpec::parse(name).expect(name).in_length_unit(1.0));
    }
    for spec in specs {
        let flat = removed(&host, &spec, &DriveRecessOptions::default());
        let pole = Point3::new(0.0, 5.4, 7.2);
        let cut = dome
            .drive_recess(
                &spec,
                pole,
                Vec3::new(0.0, -0.6, -0.8),
                &DriveRecessOptions::default(),
            )
            .unwrap_or_else(|e| panic!("{spec:?} on a dome: {e}"))
            .assert_watertight()
            .expect("watertight");
        let round = volume(&dome) - volume(&cut);
        assert!(
            round < flat && round > 0.75 * flat,
            "{spec:?}: {round} on the dome, {flat} on the flat"
        );
    }
}

/// A slot cut over a cross on one axis, as combination heads have: both
/// recesses, their common part once.
#[test]
fn recesses_combine_on_one_axis() {
    let host = plate();
    let options = DriveRecessOptions::default();
    let cross = DriveSpec::parse("PH2").expect("PH2").in_length_unit(1.0);
    let slot = DriveSpec::parse("SL1.2x8")
        .expect("slot")
        .in_length_unit(1.0);
    let both = host
        .drive_recess(&cross, top(), DOWN, &options)
        .and_then(|p| p.drive_recess(&slot, top(), DOWN, &options))
        .expect("both")
        .assert_watertight()
        .expect("watertight");
    let lost = volume(&host) - volume(&both);
    let (a, b) = (
        removed(&host, &cross, &options),
        removed(&host, &slot, &options),
    );
    assert!(lost > a.max(b) && lost < a + b, "{lost} of {a} and {b}");
}

/// A turn about the axis turns the recess: a slot's ends follow it.
#[test]
fn the_angle_turns_the_recess() {
    let host = plate();
    let slot = DriveSpec::parse("SL1.0x5.5")
        .expect("slot")
        .in_length_unit(1.0);
    for angle in [0.0, 0.5, TAU / 8.0] {
        let options = DriveRecessOptions {
            angle,
            ..DriveRecessOptions::default()
        };
        let cut = host
            .drive_recess(&slot, top(), DOWN, &options)
            .expect("cut");
        let mut corners: Vec<Point3> = cut
            .brep()
            .vertices
            .iter()
            .map(|(_, v)| v.position)
            .filter(|p| p.x.abs() < 20.0 && (p.z - 30.0).abs() < 1e-9)
            .collect();
        corners.sort_by(|a, b| a.y.atan2(a.x).total_cmp(&b.y.atan2(b.x)));
        assert_eq!(corners.len(), 4);
        let lie = corners.iter().map(|p| p.y.atan2(p.x).rem_euclid(PI));
        // The axis runs down, so the turn reads the other way from above.
        let own = (0.5_f64).atan2(2.75);
        for a in lie {
            let off = (a + angle).rem_euclid(PI);
            let off = off.min(PI - off);
            assert!(
                (off - own).abs() < 1e-9,
                "corner at {a} for a turn of {angle}"
            );
        }
    }
}
