#![warn(missing_docs)]

//! popkern-io: STEP import and export for the popkern BRep kernel.

pub mod error;
pub mod section_drawing;
pub mod step;

pub use step::document::*;
pub use step::export::{
    GregoryExportForm, StepExportOptions, StepSchema, export_step, export_step_file,
    export_step_with_report,
};
pub use step::export_tolerance::{StepExportReport, ToleranceMismatch};
pub use step::healing::HealingLevel;
pub use step::import::{StepImportOptions, StepImportResult, import_step, import_step_file};
pub use step::import_general::StepNonManifold;
