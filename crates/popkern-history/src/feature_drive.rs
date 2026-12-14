//! Parameter types of the screw drive recess (PK-1414):
//! [`Feature::DriveRecess`](crate::feature::Feature::DriveRecess).
//!
//! A designation like `"T25"` is a record-time convenience, as a
//! thread's is: the tree stores the style and its governing size as a
//! parameter, so the drive stays sliderable.

use popkern_core::naming::EntityName;
use popkern_fastener::DriveStyle;
use serde::{Deserialize, Serialize};

use crate::feature::AxisDesc;
use crate::parameter::ParameterId;

/// Where a drive recess goes.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum DrivePlacementDesc {
    /// Down an axis: its origin on the surface, its direction into the
    /// material.
    Axis(AxisDesc),
    /// Straight into a face, following it when the body changes.
    Face {
        /// The face, by stable name.
        face: EntityName,
        /// Enter at the point of the face nearest this one (world
        /// space); `None` is the face's middle.
        #[serde(default)]
        at: Option<[f64; 3]>,
    },
}

/// A screw drive recess as stored in the feature tree.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DriveRecessDesc {
    /// Where it goes.
    pub placement: DrivePlacementDesc,
    /// The drive style.
    pub style: DriveStyle,
    /// The style's governing size ([`DriveStyle::size_meaning`]).
    pub size: ParameterId,
    /// The style's secondary width; `None` takes its usual one.
    #[serde(default)]
    pub width: Option<ParameterId>,
    /// Leave a tamper-resistant centre pin.
    #[serde(default)]
    pub pin: bool,
    /// Depth of the deepest point; `None` is the style's usual depth.
    #[serde(default)]
    pub depth: Option<ParameterId>,
    /// How far every wall stands off nominal.
    pub clearance: ParameterId,
    /// Turn about the axis (an angle parameter).
    pub angle: ParameterId,
}

impl DriveRecessDesc {
    /// Every parameter with its name.
    pub(crate) fn param_ids(&self) -> Vec<(&'static str, ParameterId)> {
        let mut ids = vec![("size", self.size)];
        ids.extend(self.width.map(|id| ("width", id)));
        ids.extend(self.depth.map(|id| ("depth", id)));
        ids.push(("clearance", self.clearance));
        ids.push(("angle", self.angle));
        ids
    }

    /// The entities the recess is placed by.
    pub(crate) fn entity_names(&self) -> Vec<&EntityName> {
        match &self.placement {
            DrivePlacementDesc::Axis(AxisDesc::Edge(name))
            | DrivePlacementDesc::Face { face: name, .. } => vec![name],
            DrivePlacementDesc::Axis(AxisDesc::Literal { .. }) => Vec::new(),
        }
    }

    /// Visit the entities the recess is placed by.
    pub(crate) fn for_each_name_mut(&mut self, f: &mut dyn FnMut(&mut EntityName)) {
        match &mut self.placement {
            DrivePlacementDesc::Axis(AxisDesc::Edge(name))
            | DrivePlacementDesc::Face { face: name, .. } => f(name),
            DrivePlacementDesc::Axis(AxisDesc::Literal { .. }) => {}
        }
    }
}
