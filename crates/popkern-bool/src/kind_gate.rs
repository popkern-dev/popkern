//! The body-kind gate at a boolean operation's entry (PK-1101 S5): an
//! operand of a kind the operation does not accept is refused with
//! [`BoolError::UnsupportedBodyKind`], naming the operation, the
//! operand and the kinds it takes.

use popkern_core::topology::{BRep, BodyKind};

use crate::error::BoolError;

/// `body`'s kind when it is one of `accepted`, else the refusal naming
/// `operation` and the operand's index `operand`. Exported as
/// [`crate::require_operand_kind`] for operations built on booleans
/// (holes, hinges), which gate their target before building tools.
///
/// # Errors
///
/// [`BoolError::UnsupportedBodyKind`] when the kind is not accepted, a
/// size box refusal when the operand reaches past it.
pub fn require_operand(
    body: &BRep,
    operation: &'static str,
    operand: usize,
    accepted: &'static [BodyKind],
) -> Result<BodyKind, BoolError> {
    require_size_box(&[body])?;
    let kind = body.body_kind();
    if accepted.contains(&kind) {
        Ok(kind)
    } else {
        Err(BoolError::UnsupportedBodyKind {
            operation,
            operand,
            kind,
            accepted,
        })
    }
}

/// Refuses operands reaching past the kernel's size box: an operation
/// reading its operands' kinds itself, or answering before it reads them
/// (two bodies apart), holds them to it here.
pub(crate) fn require_size_box(bodies: &[&BRep]) -> Result<(), BoolError> {
    for body in bodies {
        body.require_size_box()
            .map_err(popkern_core::error::CoreError::Validation)?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "kind_gate_tests.rs"]
mod tests;
