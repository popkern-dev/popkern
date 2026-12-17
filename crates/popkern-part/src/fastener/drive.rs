//! Screw drive recesses on a [`Part`] (PK-1414).

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::FaceHandle;
use popkern_fastener::{DriveRecessOptions, DriveSpec};

use super::wrap;
use crate::error::PartError;
use crate::part::Part;

impl Part {
    /// Cut the recess a screwdriver of `spec` fits into, entered at
    /// `origin` along `direction` (pointing into the material), on any
    /// surface. See [`popkern_fastener::drive::drive_recess`].
    ///
    /// # Errors
    ///
    /// [`PartError::Fastener`] for dimensions that make no drive, a
    /// recess that misses the material, and kernel declines (the part is
    /// unchanged).
    pub fn drive_recess(
        &self,
        spec: &DriveSpec,
        origin: Point3,
        direction: Vec3,
        options: &DriveRecessOptions,
    ) -> Result<Part, PartError> {
        crate::part_decisions::recorded_part(move || {
            let mut part = wrap(
                "drive recess",
                popkern_fastener::drive::drive_recess(
                    self.brep(),
                    spec,
                    origin,
                    direction,
                    options,
                    self.tolerance(),
                    None,
                ),
                self.tolerance(),
                format!("{} recess", spec.style.spelling()),
            )?;
            part.merge_history_from(self);
            Ok(part)
        })
    }

    /// [`Part::drive_recess`] straight into `face`, at the point of it
    /// nearest `near` (its middle when `None`). See
    /// [`popkern_fastener::drive::drive_axis_on_face`].
    ///
    /// # Errors
    ///
    /// As [`Part::drive_recess`], and when the face has no usable middle
    /// or `near` falls off it.
    pub fn drive_recess_on_face(
        &self,
        spec: &DriveSpec,
        face: FaceHandle,
        near: Option<Point3>,
        options: &DriveRecessOptions,
    ) -> Result<Part, PartError> {
        crate::part_decisions::recorded_part(move || {
            let tolerance = self.tolerance();
            let (origin, direction) =
                popkern_fastener::drive::drive_axis_on_face(self.brep(), face, near, tolerance)
                    .map_err(|source| PartError::Fastener {
                        stage: "drive recess",
                        source: Box::new(source),
                    })?;
            self.drive_recess(spec, origin, direction, options)
        })
    }
}
