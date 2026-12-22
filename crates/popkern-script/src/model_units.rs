//! Document length units and the STEP export that declares them
//! (split from `model.rs` under the 500-line file budget; PK-462).

use popkern_history::unit::Unit;

use crate::error::ScriptError;
use crate::model::Model;

impl Model {
    /// Set the length unit new literals are recorded in: every length
    /// crosses into the kernel converted to metres (`Unit::to_si`). The
    /// resolution is the kernel's, not the document's
    /// (docs/architecture/fixed-resolution.md).
    pub fn unit(mut self, unit: Unit) -> Model {
        self.unit = unit;
        self.tree.set_length_unit(unit);
        self
    }

    /// The length unit literals are recorded in (default millimetres).
    pub fn length_unit(&self) -> Unit {
        self.unit
    }

    /// The tessellation the model's display, gates and mesh exports use:
    /// the display preset, its chord 0.005 of the model's length unit.
    pub fn display_tessellation(&self) -> popkern_mesh::TessellationOptions {
        popkern_mesh::TessellationOptions::display().in_length_unit(self.unit.to_si(1.0))
    }

    /// Export the whole model as STEP: every alive body as its own
    /// solid in one product (a gearbox's six gears, not the active
    /// one). A single-body model writes exactly what
    /// [`Part::export_step`] writes for that body.
    pub fn to_step(&mut self, path: impl AsRef<std::path::Path>) -> Result<(), ScriptError> {
        let path = path.as_ref();
        let name = path
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "part".into());
        let bytes = self.to_step_bytes(&name)?;
        std::fs::write(path, bytes).map_err(|e| {
            ScriptError::from(popkern_part::PartError::Io {
                path: path.display().to_string(),
                source: popkern_io::error::IoError::Io(e),
            })
        })
    }

    /// The STEP representation context: the kernel's (metres, its
    /// resolution), the coordinates written as the kernel holds them.
    fn step_context(&self) -> popkern_io::RepresentationContext {
        popkern_io::RepresentationContext::default()
    }

    /// The whole model as STEP Part 21 bytes with `name` as the
    /// product name — what [`Model::to_step`] writes for a path whose
    /// file stem is `name`. Hosts without a filesystem (popkern
    /// live) hand these to a download.
    pub fn to_step_bytes(&mut self, name: &str) -> Result<Vec<u8>, ScriptError> {
        let parts = self.to_parts_all()?;
        let context = self.step_context();
        let colour = self.appearance().map(|a| a.rgb_f32());
        Ok(popkern_part::step_bytes_of_styled(
            &parts, name, context, colour,
        )?)
    }
}
