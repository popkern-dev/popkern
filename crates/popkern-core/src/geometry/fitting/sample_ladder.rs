//! How densely a sampled fit is tried (FD3 S3,
//! docs/architecture/fixed-resolution.md).
//!
//! A curve fitted through marched or projected samples is checked
//! between them and refitted denser until it holds its band. Consumers
//! once each carried a short fixed ladder (17, 33, 65) tuned when the
//! resolution was 1e-6; at 1e-8 the same seams need two or three more
//! doublings, and three consumers in a row declined for want of them
//! (a seam corner, a surface-pair march, a fan end's pcurves). One
//! ladder serves every such fit.

/// The densest count a ladder reaches.
pub const LADDER_MOST: usize = 1025;

/// Sample counts from `first` doubling to [`LADDER_MOST`]: each count is
/// `2n - 1`, so an odd count's samples are all kept by the next.
pub fn sample_ladder(first: usize) -> impl Iterator<Item = usize> {
    std::iter::successors(Some(first.max(2)), |&n| {
        (n < LADDER_MOST).then(|| (2 * n - 1).min(LADDER_MOST))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_ladder_doubles_to_its_top_keeping_every_sample() {
        let counts: Vec<usize> = sample_ladder(17).collect();
        assert_eq!(counts, [17, 33, 65, 129, 257, 513, 1025]);
        assert_eq!(sample_ladder(9).last(), Some(LADDER_MOST));
        assert_eq!(sample_ladder(2000).collect::<Vec<_>>(), [2000]);
    }
}
