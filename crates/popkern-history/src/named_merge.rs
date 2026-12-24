//! A body merged into its host and named under the feature merging it.

use popkern_bool::{BoolError, BoolOperation};
use popkern_core::naming::Minting;
use popkern_core::naming_from_history::name_from_history;
use popkern_core::topology::BRep;

/// `host` combined with `tool`, the result named under `minting`: what
/// `tool` left untouched of `host` keeps its names.
pub(crate) fn merge(
    operation: BoolOperation,
    host: BRep,
    tool: BRep,
    minting: Minting,
) -> Result<BRep, BoolError> {
    if let Some(minting) = minting.by_matching() {
        return popkern_bool::boolean_by_matching(operation, host, tool, minting);
    }
    let mut result = popkern_bool::boolean_ref(operation, &host, &tool)?;
    name_from_history(&mut [&mut result], &[&host, &tool], minting.operation);
    Ok(result)
}
