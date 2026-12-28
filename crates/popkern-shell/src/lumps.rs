//! The solids a shell leaves where its body has voids.

use popkern_core::topology::BRep;

use crate::error::ShellError;

/// Sort the walls of a `source` of several shells into solids. Each shell
/// of it is walled apart from the others (a box with a ball-shaped void,
/// hollowed, is a box's wall with a ball's wall standing free inside), and
/// the assembly files them all under one.
///
/// # Errors
///
/// [`ShellError::LumpsUnsorted`] where nothing says which wall stands in
/// which.
pub(crate) fn sort_lumps(result: &mut BRep, source: &BRep) -> Result<(), ShellError> {
    if source.back_shell_count() > 1 {
        popkern_bool::sort_into_solids(result)
            .map_err(|why| ShellError::LumpsUnsorted(Box::new(why)))?;
    }
    Ok(())
}
