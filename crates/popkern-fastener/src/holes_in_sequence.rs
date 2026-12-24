//! A tapped hole cut in sequence (`TapCutRung::InSequence`): the bore,
//! the thread and the entry chamfer subtracted in turn, where the
//! one-tool cut cannot serve.

use popkern_core::geometry::transform::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_sketch::ProfileShape;

use super::subtract_placed;
use crate::FastenerError;
use crate::engine::{extrude_shape, revolved_tool, subtract, thread_tool};
use crate::tap_tool::TapToolInputs;

/// The hole's bore, thread and entry chamfer subtracted in turn, with
/// the placed tools.
pub(super) fn cut_in_sequence(
    body: &BRep,
    inputs: &TapToolInputs<'_>,
    placement: &Transform3,
    stage: &str,
    tolerance: Tolerance,
) -> Result<(BRep, Vec<BRep>), FastenerError> {
    let mut tools = Vec::new();
    let bore = extrude_shape(
        ProfileShape::Circle {
            radius: inputs.r_bore,
        },
        -inputs.up,
        inputs.up + inputs.bore_depth,
        "tap bore",
        tolerance,
    )?;
    let mut result = subtract_placed(body, &bore, placement, (stage, tolerance), &mut tools)?;
    let thread = thread_tool(
        inputs.spec,
        inputs.ridge,
        inputs.thread_span.0,
        inputs.thread_span.1,
        None,
        Some(placement),
        stage,
        tolerance,
    )?;
    if let Some(thread) = thread {
        result = subtract(&result, &thread, stage, tolerance)?.after(&result);
        tools.push(thread);
    }
    if let Some(profile) = inputs.ring {
        let ring = revolved_tool(profile, "tap entry chamfer", tolerance)?;
        result = subtract_placed(&result, &ring, placement, (stage, tolerance), &mut tools)?
            .after(&result);
    }
    Ok((result, tools))
}
