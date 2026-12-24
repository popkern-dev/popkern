//! Cutting a drive recess into a body.

use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::naming::Minting;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind};

use popkern_bool::{PointClassification, face_bounding_boxes, point_in_solid_final};

use super::bit::{Prong, default_depth, footprint_radius, prongs};
use super::spec::{DriveSpec, positive};
use crate::FastenerError;
use crate::engine::subtract;
use crate::holes::axis_placement;

/// How far above the origin the bit reaches, over its footprint radius:
/// it clears a surface rising at up to 45° across the whole footprint.
const HEADROOM: f64 = 1.25;

const STAGE: &str = "drive recess";

/// Options for [`drive_recess`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DriveRecessOptions {
    /// Depth of the deepest point below the origin, along the axis
    /// (`None`: the style's usual depth).
    pub depth: Option<f64>,
    /// How far every wall stands off nominal, making room for the driver
    /// (0.1 to 0.2 mm suits printed parts).
    pub clearance: f64,
    /// Turn about the axis, in radians.
    pub angle: f64,
}

/// Cut the recess a screwdriver of `spec` fits into `body`, entered at
/// `origin` along `direction` (pointing into the material).
///
/// The surface may be of any kind and may tilt: the bit is cut straight
/// down the axis, so the recess follows the surface at its mouth and is
/// flat or pointed at its floor.
///
/// # Errors
///
/// [`FastenerError::InvalidDrive`] / [`FastenerError::InvalidSpec`] for
/// dimensions that make no drive, [`FastenerError::DrivePlacement`] when
/// the bit misses the material or its top is buried in it, and kernel
/// declines (the input body is unchanged on failure).
pub fn drive_recess(
    body: &BRep,
    spec: &DriveSpec,
    origin: Point3,
    direction: Vec3,
    options: &DriveRecessOptions,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        cut(body, spec, (origin, direction), options).map(|(result, _)| result)
    })
}

/// [`drive_recess`], its result named by matching it against the body and
/// the bits it cut, for a document stored under naming scheme 1 to 8.
///
/// # Errors
///
/// As [`drive_recess`].
pub fn drive_recess_by_matching(
    body: &BRep,
    spec: &DriveSpec,
    origin: Point3,
    direction: Vec3,
    options: &DriveRecessOptions,
    minting: Minting,
) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        let (mut result, bits) = cut(body, spec, (origin, direction), options)?;
        let tools: Vec<&BRep> = bits.iter().collect();
        popkern_bool::name_by_matching(&mut result, body, &tools, &Tolerance::default(), minting);
        Ok(result)
    })
}

/// The body with the recess cut, and the bits that cut it.
fn cut(
    body: &BRep,
    spec: &DriveSpec,
    (origin, direction): (Point3, Vec3),
    options: &DriveRecessOptions,
) -> Result<(BRep, Vec<BRep>), FastenerError> {
    let tolerance = Tolerance::default();
    popkern_bool::require_operand_kind(body, STAGE, 0, &[BodyKind::Solid]).map_err(|source| {
        FastenerError::Boolean {
            stage: STAGE.into(),
            source,
        }
    })?;
    spec.validate()?;
    let clearance = options.clearance;
    if !(clearance.is_finite() && clearance >= 0.0) {
        return Err(FastenerError::InvalidSpec {
            field: "clearance",
            value: clearance,
            requirement: "finite and >= 0",
        });
    }
    if !options.angle.is_finite() {
        return Err(FastenerError::InvalidSpec {
            field: "angle",
            value: options.angle,
            requirement: "finite",
        });
    }
    let depth = options.depth.unwrap_or_else(|| default_depth(spec));
    positive("depth", depth)?;
    let up = HEADROOM * footprint_radius(spec, clearance);
    let placement =
        axis_placement(origin, direction, STAGE)?.compose(&Transform3::rotation_z(options.angle));
    let bits = prongs(spec, depth, up, clearance, tolerance)?;
    let mut result = body.clone().as_result();
    let mut placed_bits = Vec::with_capacity(bits.len());
    for prong in &bits {
        decline_buried(body, prong, up, &placement)?;
        let placed = prong
            .body
            .transform(&placement)
            .map_err(|e| FastenerError::Construction {
                stage: STAGE.into(),
                detail: format!("placing the bit failed: {e}"),
            })?;
        let cut = subtract(&result, &placed, STAGE, tolerance)?.after(&result);
        if cut.faces.len() == result.faces.len() {
            return Err(FastenerError::DrivePlacement {
                detail: "the recess misses the material: the axis must start on the surface \
                     and point into it"
                    .into(),
            });
        }
        result = cut;
        placed_bits.push(placed);
    }
    Ok((result, placed_bits))
}

/// Decline a bit whose top lies in the material: the cut would leave a
/// roof over part of the recess, and no driver could reach it.
fn decline_buried(
    body: &BRep,
    prong: &Prong,
    up: f64,
    placement: &Transform3,
) -> Result<(), FastenerError> {
    let boxes = face_bounding_boxes(body);
    let [cx, cy] = prong.centre;
    let top = prong
        .body
        .vertices
        .iter()
        .map(|(_, v)| v.position)
        .filter(|p| (p.z + up).abs() <= 1e-3 * up)
        // Just inside the bit, so a wall it runs along is not read.
        .map(|p| Point3::new(cx + 0.95 * (p.x - cx), cy + 0.95 * (p.y - cy), -0.99 * up))
        .chain([Point3::new(cx, cy, -0.99 * up)]);
    for p in top {
        let p = placement.apply_point(&p);
        let lies = point_in_solid_final(&p, body, &boxes).or_decline(|reason| {
            FastenerError::DrivePlacement {
                detail: format!("whether the recess opens under material is undecided: {reason}"),
            }
        })?;
        if lies == PointClassification::Inside {
            return Err(FastenerError::DrivePlacement {
                detail: "the recess opens under material: start the axis on the surface, facing \
                         it within 45 degrees, with room above for the driver"
                    .into(),
            });
        }
    }
    Ok(())
}
