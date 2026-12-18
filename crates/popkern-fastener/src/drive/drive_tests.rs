// Compiled only under #[cfg(test)] (see mod.rs).
use popkern_math::PortableMath;
use popkern_sketch::ProfileShape;
use popkern_sketch::profile::PathSegment;

use super::outline::outline;
use super::sizes::{PHILLIPS, TORX};
use super::*;
use crate::FastenerError;

#[test]
fn designations_name_the_published_sizes() {
    for (text, style, size, width, pin) in [
        ("PH2", DriveStyle::Phillips, 6.0, None, false),
        ("pz0", DriveStyle::Pozidriv, 3.0, None, false),
        ("T25", DriveStyle::Torx, 4.5, None, false),
        ("TX30", DriveStyle::Torx, 5.6, None, false),
        ("TR25", DriveStyle::Torx, 4.5, None, true),
        ("H2.5", DriveStyle::Hex, 2.5, None, false),
        ("SQ2", DriveStyle::Square, 2.86, None, false),
        ("R3", DriveStyle::Square, 3.38, None, false),
        ("SL5.5", DriveStyle::Slotted, 5.5, None, false),
        (" SL1.0x5.5 ", DriveStyle::Slotted, 5.5, Some(1.0), false),
        ("TA20", DriveStyle::Triangle, 2.0, None, false),
        ("P5", DriveStyle::Pentalobe, 1.2, None, false),
    ] {
        let spec = DriveSpec::parse(text).expect(text).in_length_unit(1.0);
        assert_eq!(
            (spec.style, spec.size, spec.width, spec.pin),
            (style, size, width, pin),
            "{text}"
        );
    }
}

#[test]
fn unknown_designations_say_what_is_known() {
    for (text, says) in [
        ("PH9", "0 to 4"),
        ("T26", "25, 27"),
        ("SQ7", "00, 0, 1"),
        ("P3", "P2, P5"),
        ("H", "across flats"),
        ("SL5x1", "width larger"),
        ("XZN8", "a style and a size"),
        ("", "expected"),
    ] {
        let Err(FastenerError::UnknownDesignation { detail, .. }) = DriveSpec::parse(text) else {
            panic!("'{text}' must be unknown");
        };
        assert!(detail.contains(says), "'{text}': {detail}");
    }
}

#[test]
fn every_style_spells_itself() {
    for style in DriveStyle::ALL {
        assert_eq!(DriveStyle::from_spelling(style.spelling()), Some(style));
        assert!(!style.size_meaning().is_empty());
    }
    assert_eq!(DriveStyle::from_spelling("robertson"), None);
}

/// Every published Torx size closes into lobes and flutes tangent to each
/// other, between its two published diameters.
#[test]
fn torx_outlines_touch_both_diameters_smoothly() {
    for &(number, a, b) in TORX {
        for clearance in [0.0, 0.02 * a] {
            let spec = DriveSpec::new(DriveStyle::Torx, a).with_millimetre(1.0);
            let Ok(Some(ProfileShape::Path { start, segments })) = outline(&spec, clearance) else {
                panic!("T{number} has an outline");
            };
            assert_eq!(segments.len(), 12);
            let mut from = start;
            let mut leaving: Option<[f64; 2]> = None;
            let mut first = None;
            for (k, segment) in segments.iter().enumerate() {
                let PathSegment::Arc { via, to } = segment else {
                    panic!("arcs only");
                };
                let r = via[0].phypot(via[1]);
                let expected = if k % 2 == 0 { a } else { b } / 2.0 + clearance;
                assert!((r - expected).abs() < 1e-9, "T{number} arc {k}: {r}");
                let (enter, leave) = end_tangents(from, *via, *to);
                if let Some(l) = leaving {
                    let turn = l[0] * enter[1] - l[1] * enter[0];
                    assert!(turn.abs() < 1e-7, "T{number} corner at {k}: {turn}");
                }
                first.get_or_insert(enter);
                leaving = Some(leave);
                from = *to;
            }
            let (Some(l), Some(f)) = (leaving, first) else {
                panic!("segments");
            };
            assert!((l[0] * f[1] - l[1] * f[0]).abs() < 1e-7);
            assert!((from[0] - start[0]).abs() + (from[1] - start[1]).abs() < 1e-9);
        }
    }
}

/// Unit tangents at both ends of the arc from `p` through `m` to `q`.
fn end_tangents(p: [f64; 2], m: [f64; 2], q: [f64; 2]) -> ([f64; 2], [f64; 2]) {
    let (ax, ay, bx, by) = (m[0] - p[0], m[1] - p[1], q[0] - p[0], q[1] - p[1]);
    let d = 2.0 * (ax * by - ay * bx);
    let (a2, b2) = (ax * ax + ay * ay, bx * bx + by * by);
    let c = [(by * a2 - ay * b2) / d, (ax * b2 - bx * a2) / d];
    let r = c[0].phypot(c[1]);
    // Counter-clockwise when p, m, q turn left.
    let s = if d > 0.0 { 1.0 } else { -1.0 } / r;
    let end = [bx - c[0], by - c[1]];
    ([s * c[1], -s * c[0]], [-s * end[1], s * end[0]])
}

/// Wing thickness at the point's edge of a PH section whose flutes have
/// this root: flats `e` wide at an angle, or a round of a radius.
fn wing_thickness(b: f64, g: f64, root: PhRoot) -> f64 {
    let opening = 46.0_f64.to_radians();
    // Where the flanks' lines meet on the flute's middle, off the axis.
    let meet = match root {
        PhRoot::Flats { e, angle } => {
            b / 2.0 + e / 2.0 * (1.0 / (angle / 2.0).to_radians().ptan() - 1.0 / opening.ptan())
        }
        PhRoot::Round { radius } => b / 2.0 + radius - radius / opening.psin(),
    };
    // Flanks close in on the wing by a degree outward.
    let on_diagonal = meet / 2.0_f64.sqrt();
    2.0 * (on_diagonal - (g / 2.0 - on_diagonal) * 1.0_f64.to_radians().ptan())
}

#[derive(Clone, Copy)]
enum PhRoot {
    Flats { e: f64, angle: f64 },
    Round { radius: f64 },
}

/// The wing thickness the built section has at the point's edge is in
/// the standard's f, which the construction never reads, and no point in
/// tolerance has a thicker wing: the recess takes them all.
#[test]
fn phillips_sections_give_the_thickest_published_wing() {
    // ISO 8764-1 Table 1 and Figure 1: f (min, max), and the roots at the
    // ends of their tolerances.
    let flats = |e: f64, angle: f64| {
        [
            (e, angle),
            (e, angle + 0.5),
            (e + 0.05, angle),
            (e + 0.05, angle + 0.5),
        ]
        .map(|(e, angle)| PhRoot::Flats { e, angle })
        .to_vec()
    };
    let round = [0.21, 0.28].map(|radius| PhRoot::Round { radius }).to_vec();
    let published = [
        (0.26, 0.31, round),
        (0.48, 0.53, flats(0.49, 138.0)),
        (0.59, 0.64, flats(1.08, 140.0)),
        (0.73, 0.81, flats(2.07, 146.0)),
        (1.04, 1.12, flats(2.71, 153.0)),
    ];
    for (row, (low, high, roots)) in PHILLIPS.iter().zip(published) {
        let built = match row.root_angle {
            Some(angle) => PhRoot::Flats { e: row.e, angle },
            None => PhRoot::Round {
                radius: row.root_radius,
            },
        };
        let thickness = wing_thickness(row.b, row.g, built);
        assert!(
            thickness > low && thickness < high,
            "blade {}: {thickness} outside {low}..{high}",
            row.blade
        );
        for root in roots {
            let other = wing_thickness(row.b, row.g, root);
            assert!(
                other <= thickness + 1e-12,
                "blade {}: a point in tolerance has wings {other}, the recess {thickness}",
                row.blade
            );
        }
    }
}

#[test]
fn drives_that_cannot_exist_are_refused() {
    let hex = DriveSpec::new(DriveStyle::Hex, 5.0).with_millimetre(1.0);
    for bad in [
        hex.with_width(1.0),
        DriveSpec::new(DriveStyle::Phillips, 6.0)
            .with_millimetre(1.0)
            .with_pin(),
        DriveSpec::new(DriveStyle::TorqSet, 5.0)
            .with_millimetre(1.0)
            .with_width(2.5),
        DriveSpec::new(DriveStyle::Spanner, 5.0)
            .with_millimetre(1.0)
            .with_width(5.0),
    ] {
        assert!(
            matches!(bad.validate(), Err(FastenerError::InvalidDrive { .. })),
            "{bad:?}"
        );
    }
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            DriveSpec::new(DriveStyle::Torx, size)
                .with_millimetre(1.0)
                .validate(),
            Err(FastenerError::InvalidSpec { field: "size", .. })
        ));
    }
    let torx = DriveSpec::new(DriveStyle::Torx, 4.5).with_millimetre(1.0);
    assert!(outline(&torx, 2.0).is_err(), "the flutes close");
}
