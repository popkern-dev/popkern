//! The driver bit as a solid: what a recess takes away.

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_math::PortableMath;
use popkern_sketch::ProfileShape;

use super::cross::Cross;
use super::outline::outline;
use super::spec::{DriveSpec, DriveStyle};
use crate::FastenerError;
use crate::engine::{extrude_shape, subtract};

/// Radius of a tamper-resistant pin over half the drive's size, and its
/// height over the recess depth (representative: driver makers differ).
const PIN_RADIUS: f64 = 0.3;
const PIN_HEIGHT: f64 = 0.75;

const STAGE: &str = "drive bit";

/// One prong of a bit and the axis it is centred on.
pub(super) struct Prong {
    pub body: BRep,
    pub centre: [f64; 2],
}

/// The depth a recess takes when none is given: about what the common
/// screw standards give the style.
pub(super) fn default_depth(spec: &DriveSpec) -> f64 {
    if let Some(cross) = Cross::of(spec) {
        return cross.default_depth();
    }
    match spec.style {
        DriveStyle::Slotted => 1.6 * spec.resolved_width(),
        DriveStyle::Spanner => 1.2 * spec.resolved_width(),
        DriveStyle::Square | DriveStyle::Triangle | DriveStyle::TripleSquare => 0.7 * spec.size,
        DriveStyle::TriWing | DriveStyle::TorqSet => 0.35 * spec.size,
        DriveStyle::Torx | DriveStyle::Pentalobe => 0.5 * spec.size,
        _ => 0.6 * spec.size,
    }
}

/// The radius about the axis that holds the whole bit.
pub(super) fn footprint_radius(spec: &DriveSpec, clearance: f64) -> f64 {
    let half = spec.size / 2.0;
    clearance * 2.0
        + match spec.style {
            DriveStyle::Slotted | DriveStyle::TriWing | DriveStyle::TorqSet => {
                half.phypot(spec.resolved_width())
            }
            DriveStyle::Spanner => half + spec.resolved_width() / 2.0,
            DriveStyle::Hex | DriveStyle::DoubleHex => half * 1.155,
            DriveStyle::Square | DriveStyle::TripleSquare => half * 1.415,
            DriveStyle::Triangle => spec.size * 0.667,
            _ => half,
        }
}

/// The bit for `spec`, from `up` above the surface (z = 0) to `depth`
/// below it, every wall `clearance` out from nominal.
pub(super) fn prongs(
    spec: &DriveSpec,
    depth: f64,
    up: f64,
    clearance: f64,
    tolerance: Tolerance,
) -> Result<Vec<Prong>, FastenerError> {
    let centred = |body| {
        vec![Prong {
            body,
            centre: [0.0, 0.0],
        }]
    };
    if let Some(cross) = Cross::of(spec) {
        return Ok(centred(cross.build(depth, up, clearance, tolerance)?));
    }
    let Some(section) = outline(spec, clearance)? else {
        // The spanner's two holes.
        let radius = spec.resolved_width() / 2.0 + clearance;
        return [1.0, -1.0]
            .into_iter()
            .map(|side| {
                let hole = ProfileShape::Circle { radius };
                let hole = extrude_shape(hole, -up, up + depth, STAGE, tolerance)?;
                let centre = [side * spec.size / 2.0, 0.0];
                let body = hole
                    .transform(&popkern_core::geometry::transform::Transform3::translation(
                        centre[0], centre[1], 0.0,
                    ))
                    .map_err(|e| FastenerError::Construction {
                        stage: STAGE.into(),
                        detail: format!("placing a spanner hole failed: {e}"),
                    })?;
                Ok(Prong { body, centre })
            })
            .collect();
    };
    let body = extrude_shape(section, -up, up + depth, STAGE, tolerance)?;
    if !spec.pin {
        return Ok(centred(body));
    }
    // A hole up the bit leaves the pin standing. It runs out of the
    // bit's end, so the pin's foot is the recess floor.
    let pin = ProfileShape::Circle {
        radius: PIN_RADIUS * spec.size / 2.0,
    };
    let height = PIN_HEIGHT * depth;
    let hole = extrude_shape(pin, depth - height, 2.0 * height, STAGE, tolerance)?;
    Ok(centred(subtract(&body, &hole, STAGE, tolerance)?))
}
