//! Holes and threads cut into a Part (split from `fastener/mod.rs` for
//! the file budget).

use super::*;

impl Part {
    /// Cut a tapped (threaded) hole: a bore at the internal minor
    /// diameter plus a real modeled internal thread with the
    /// requested fit clearance, entered at `origin` along
    /// `direction` (pointing into the material). See
    /// [`popkern_fastener::holes::tapped_hole`].
    ///
    /// # Errors
    ///
    /// [`PartError::Fastener`] for spec/clearance problems; kernel
    /// boolean diagnostics if a cut declines (the part is unchanged).
    pub fn tapped_hole(
        &self,
        spec: &ThreadSpec,
        origin: Point3,
        direction: Vec3,
        depth: HoleDepth,
        options: &TapOptions,
    ) -> Result<Part, PartError> {
        crate::part_decisions::recorded_part(move || {
            let mut part = wrap(
                "tapped hole",
                popkern_fastener::holes::tapped_hole(
                    self.brep(),
                    spec,
                    origin,
                    direction,
                    depth,
                    options,
                    self.tolerance(),
                ),
                self.tolerance(),
                format!("tapped hole M{}", spec.major_diameter()),
            )?;
            part.merge_history_from(self);
            Ok(part)
        })
    }

    /// Cut a plain clearance hole for a screw of `spec`, with
    /// optional countersink (flush 90° head) or counterbore (sunk
    /// socket head). See [`popkern_fastener::holes::clearance_hole`].
    ///
    /// # Errors
    ///
    /// As [`Part::tapped_hole`].
    pub fn clearance_hole(
        &self,
        spec: &ThreadSpec,
        origin: Point3,
        direction: Vec3,
        depth: HoleDepth,
        options: &ClearanceHoleOptions,
    ) -> Result<Part, PartError> {
        crate::part_decisions::recorded_part(move || {
            let mut part = wrap(
                "clearance hole",
                popkern_fastener::holes::clearance_hole(
                    self.brep(),
                    spec,
                    origin,
                    direction,
                    depth,
                    options,
                    self.tolerance(),
                ),
                self.tolerance(),
                format!("clearance hole M{}", spec.major_diameter()),
            )?;
            part.merge_history_from(self);
            Ok(part)
        })
    }

    /// Cut an external thread onto an existing (cylindrical) shank
    /// region between `z_from` and `z_to` measured along `direction`
    /// from `origin`. See
    /// [`popkern_fastener::holes::external_thread`].
    ///
    /// # Errors
    ///
    /// As [`Part::tapped_hole`].
    pub fn external_thread(
        &self,
        spec: &ThreadSpec,
        origin: Point3,
        direction: Vec3,
        z_from: f64,
        z_to: f64,
    ) -> Result<Part, PartError> {
        crate::part_decisions::recorded_part(move || {
            let mut part = wrap(
                "external thread",
                popkern_fastener::holes::external_thread(
                    self.brep(),
                    spec,
                    origin,
                    direction,
                    z_from,
                    z_to,
                    self.tolerance(),
                ),
                self.tolerance(),
                format!("external thread M{}", spec.major_diameter()),
            )?;
            part.merge_history_from(self);
            Ok(part)
        })
    }
}
