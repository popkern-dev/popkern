//! What a classifier decides of a fragment.

/// Selection decision for a fragment.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FragmentSelection {
    /// Whether to include this fragment in the result.
    pub keep: bool,
    /// Whether to flip the surface normal of this fragment.
    pub flip: bool,
}
