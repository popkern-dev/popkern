//! Cross-sections of the straight-walled drives, centred on the axis.
//! A clearance moves every wall out by the same distance.

use std::f64::consts::{PI, TAU};

use popkern_math::PortableMath;
use popkern_sketch::ProfileShape;
use popkern_sketch::profile::PathSegment;

use super::sizes;
use super::spec::{DriveSpec, DriveStyle};
use crate::FastenerError;

/// Lobe radius of a Torx socket over its diameter across the lobes. ISO
/// 10664 fixes the two diameters and leaves the arcs to its gauges; the
/// flute arcs follow from this one by tangency.
const TORX_LOBE: f64 = 0.08;
/// Lobe radius and inner diameter of a pentalobe, over its outer
/// diameter (representative: no standard exists).
const PENTALOBE_LOBE: f64 = 0.13;
const PENTALOBE_INNER: f64 = 0.74;

fn polar(r: f64, a: f64) -> [f64; 2] {
    [r * a.pcos(), r * a.psin()]
}

/// The outline of a straight-walled single-hole drive grown by
/// `clearance`, or `None` for the styles built another way.
pub(super) fn outline(
    spec: &DriveSpec,
    clearance: f64,
) -> Result<Option<ProfileShape<f64>>, FastenerError> {
    let apothem = spec.size / 2.0 + clearance;
    Ok(Some(match spec.style {
        DriveStyle::Slotted => ProfileShape::Rect {
            width: spec.size + 2.0 * clearance,
            height: spec.resolved_width() + 2.0 * clearance,
        },
        DriveStyle::Hex => star(apothem, 6, 1),
        DriveStyle::DoubleHex => star(apothem, 6, 2),
        DriveStyle::Square => star(apothem, 4, 1),
        DriveStyle::TripleSquare => star(apothem, 4, 3),
        // The height is the inscribed circle's diameter and a half.
        DriveStyle::Triangle => star(spec.size / 3.0 + clearance, 3, 1),
        DriveStyle::Torx => {
            let inner = torx_inner(spec);
            lobes(spec, 6, inner, TORX_LOBE * spec.size, clearance)?
        }
        DriveStyle::Pentalobe => {
            let inner = PENTALOBE_INNER * spec.size;
            lobes(spec, 5, inner, PENTALOBE_LOBE * spec.size, clearance)?
        }
        DriveStyle::TriWing => offset_wings(spec, 3, clearance),
        DriveStyle::TorqSet => offset_wings(spec, 4, clearance),
        DriveStyle::Phillips
        | DriveStyle::Pozidriv
        | DriveStyle::TriPoint
        | DriveStyle::Spanner => return Ok(None),
    }))
}

/// `copies` regular polygons of `sides` sides about one inscribed circle,
/// evenly turned: the outline of their union.
fn star(apothem: f64, sides: u32, copies: u32) -> ProfileShape<f64> {
    let half_corner = PI / f64::from(sides);
    let step = TAU / f64::from(sides * copies);
    let tip = apothem / half_corner.pcos();
    let notch = apothem / (half_corner - step / 2.0).pcos();
    let mut points = Vec::new();
    for k in 0..sides * copies {
        let a = f64::from(k) * step;
        points.push(polar(tip, a));
        if copies > 1 {
            points.push(polar(notch, a + step / 2.0));
        }
    }
    ProfileShape::Polygon { points }
}

/// Diameter across a Torx socket's flutes: the table's B, or the
/// nearest size's proportion.
fn torx_inner(spec: &DriveSpec) -> f64 {
    let size = spec.size / spec.millimetre;
    let nearest = sizes::TORX
        .iter()
        .min_by(|a, b| (a.1 - size).abs().total_cmp(&(b.1 - size).abs()));
    nearest.map_or(0.72 * spec.size, |(_, a, b)| spec.size * b / a)
}

/// `count` round lobes joined by round flutes, every join tangent.
fn lobes(
    spec: &DriveSpec,
    count: u32,
    inner: f64,
    lobe_radius: f64,
    clearance: f64,
) -> Result<ProfileShape<f64>, FastenerError> {
    let half_step = PI / f64::from(count);
    let (outer, inner) = (spec.size / 2.0, inner / 2.0);
    // Lobe centres at `a`, flute centres at `inner + flute`; the two
    // circles touch, (a, inner + flute) apart by the sum of the radii.
    // The flute's square cancels, leaving it linear.
    let a = outer - lobe_radius;
    let c = half_step.pcos();
    let flute = (a * a + inner * inner - 2.0 * a * inner * c - lobe_radius * lobe_radius)
        / (2.0 * (lobe_radius + a * c - inner));
    if !(flute.is_finite() && flute > clearance) {
        return Err(FastenerError::InvalidDrive {
            style: spec.style.spelling(),
            detail: format!(
                "a clearance of {clearance} closes the flutes between the lobes \
                 (their radius is {flute:.4})"
            ),
        });
    }
    let reach = inner + flute;
    let part = lobe_radius / (lobe_radius + flute);
    // Where a lobe meets the flute beside it, on the line of centres. A
    // clearance grows the lobe and shrinks the flute about their centres.
    let join = |lobe: f64, side: f64| -> [f64; 2] {
        let p = polar(a, lobe);
        let q = polar(reach, lobe + side * half_step);
        let t = part + clearance / (lobe_radius + flute);
        [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]
    };
    let mut segments = Vec::new();
    for k in 0..count {
        let lobe = 2.0 * half_step * f64::from(k);
        segments.push(PathSegment::Arc {
            via: polar(outer + clearance, lobe),
            to: join(lobe, 1.0),
        });
        let next = 2.0 * half_step * f64::from((k + 1) % count);
        segments.push(PathSegment::Arc {
            via: polar(inner + clearance, lobe + half_step),
            to: join(next, -1.0),
        });
    }
    Ok(ProfileShape::Path {
        start: join(0.0, -1.0),
        segments,
    })
}

/// `count` slots from the middle out, each lying to the left of its
/// radius so that no two line up.
fn offset_wings(spec: &DriveSpec, count: u32, clearance: f64) -> ProfileShape<f64> {
    let step = TAU / f64::from(count);
    let reach = spec.size / 2.0 + clearance;
    let width = spec.resolved_width();
    // Each slot spans [-clearance, width + clearance] left of its radius.
    let (right, left) = (-clearance, width + clearance);
    let at = |angle: f64, along: f64, across: f64| -> [f64; 2] {
        let (s, c) = (angle.psin(), angle.pcos());
        [along * c - across * s, along * s + across * c]
    };
    let mut points = Vec::new();
    for k in 0..count {
        let angle = f64::from(k) * step;
        points.push(at(angle, reach, right));
        points.push(at(angle, reach, left));
        // Where this slot's left wall meets the next slot's right wall.
        let along = (left * step.pcos() - right) / step.psin();
        points.push(at(angle, along, left));
    }
    ProfileShape::Polygon { points }
}
