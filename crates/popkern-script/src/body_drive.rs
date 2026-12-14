//! The screw drive recess verb (PK-1414): `drive_recess` on [`Body`].

use popkern_fastener::DriveStyle;
use popkern_history::feature::Feature;
use popkern_history::feature_drive::{DrivePlacementDesc, DriveRecessDesc};
use popkern_history::unit::Unit;

use crate::FaceSelector;
use crate::body::Body;
use crate::body_recipes::AxisSpec;
use crate::error::ScriptError;
use crate::model::Model;
use crate::scalar::Scalar;

/// Where a drive recess goes.
#[derive(Debug, Clone)]
pub enum DrivePlacement {
    /// Down an axis starting on the surface and pointing into the
    /// material.
    Axis(AxisSpec),
    /// Straight into the one face the query selects.
    Face {
        /// The face.
        face: FaceSelector,
        /// Enter at the point of the face nearest this one (model
        /// units); `None` is the face's middle.
        at: Option<[f64; 3]>,
    },
}

/// A screw drive: lengths in the model unit. See
/// [`DriveStyle::size_meaning`] for what each style's size measures.
#[derive(Debug, Clone)]
pub struct DriveArg {
    /// The style.
    pub style: DriveStyle,
    /// The governing size.
    pub size: Scalar,
    /// The secondary width, for the styles that have one.
    pub width: Option<Scalar>,
    /// Leave a tamper-resistant centre pin (hex and torx).
    pub pin: bool,
}

/// Options for [`Body::drive_recess`].
#[derive(Debug, Clone, Default)]
pub struct DriveRecessArgs {
    /// Depth of the deepest point (`None`: the style's usual depth).
    pub depth: Option<Scalar>,
    /// How far every wall stands off nominal (`None`: not at all).
    pub clearance: Option<Scalar>,
    /// Turn about the axis, in degrees (`None`: not at all).
    pub angle: Option<Scalar>,
}

impl Body {
    /// Cut the recess a screwdriver fits into the body, on a surface of
    /// any kind: a slot, a cross, a hex, a Torx and their relatives
    /// ([`DriveStyle`]).
    pub fn drive_recess(
        self,
        model: &mut Model,
        placement: DrivePlacement,
        drive: DriveArg,
        options: DriveRecessArgs,
        label: &str,
    ) -> Result<Body, ScriptError> {
        let unit = model.unit;
        let mut records = Vec::new();
        let placement = match placement {
            DrivePlacement::Axis(axis) => {
                DrivePlacementDesc::Axis(self.axis(model, axis, &mut records)?)
            }
            DrivePlacement::Face { face, at } => DrivePlacementDesc::Face {
                face: self.one_face_recorded(model, "face", &face, &mut records)?,
                at: at.map(|p| p.map(|c| unit.to_si(c))),
            },
        };
        let zero = || Scalar::from(0.0);
        let desc = DriveRecessDesc {
            placement,
            style: drive.style,
            size: Body::bind(model, "size", &drive.size, unit)?,
            width: drive
                .width
                .map(|s| Body::bind(model, "width", &s, unit))
                .transpose()?,
            pin: drive.pin,
            depth: options
                .depth
                .map(|s| Body::bind(model, "depth", &s, unit))
                .transpose()?,
            clearance: Body::bind(
                model,
                "clearance",
                &options.clearance.unwrap_or_else(zero),
                unit,
            )?,
            angle: Body::bind(
                model,
                "angle",
                &options.angle.unwrap_or_else(zero),
                Unit::Degrees,
            )?,
        };
        self.record(model, Feature::DriveRecess(desc), label, records)
    }
}
