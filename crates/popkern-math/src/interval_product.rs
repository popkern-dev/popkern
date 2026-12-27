//! Which two of the four products of two intervals' ends are the ends of
//! their product, read off the signs.

use super::Interval;

impl Interval {
    /// The products that end `self * rhs`, unrounded; `None` where both
    /// factors cross zero and all four have to be compared.
    #[inline]
    pub(super) fn product_ends(self, rhs: Interval) -> Option<(f64, f64)> {
        let (a, b, c, d) = (self.lo, self.hi, rhs.lo, rhs.hi);
        match (a >= 0.0, b <= 0.0, c >= 0.0, d <= 0.0) {
            (true, _, true, _) => Some((a * c, b * d)),
            (true, _, _, true) => Some((b * c, a * d)),
            (_, true, true, _) => Some((a * d, b * c)),
            (_, true, _, true) => Some((b * d, a * c)),
            // One factor crosses zero: the other's far end makes both.
            (true, _, _, _) => Some((b * c, b * d)),
            (_, true, _, _) => Some((a * d, a * c)),
            (_, _, true, _) => Some((a * d, b * d)),
            (_, _, _, true) => Some((b * c, a * c)),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Interval;

    /// The ends picked by sign are the least and the most of all four, for
    /// every way two intervals can lie about zero.
    #[test]
    fn the_signs_pick_the_least_and_the_most() {
        let ends = [-7.5, -3.0, -1e-300, 0.0, 1e-300, 0.3, 11.0];
        let all: Vec<Interval> = (0..ends.len())
            .flat_map(|i| (i..ends.len()).map(move |j| Interval::spanning(ends[i], ends[j])))
            .collect();
        let mut picked = 0;
        for x in &all {
            for y in &all {
                let four = [x.lo * y.lo, x.lo * y.hi, x.hi * y.lo, x.hi * y.hi];
                let least = four.iter().copied().fold(f64::INFINITY, f64::min);
                let most = four.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                if let Some((lo, hi)) = x.product_ends(*y) {
                    assert_eq!((lo, hi), (least, most), "{x:?} {y:?}");
                    picked += 1;
                } else {
                    assert!(x.contains_zero() && y.contains_zero(), "{x:?} {y:?}");
                }
            }
        }
        assert!(picked > 400, "{picked} of {}", all.len() * all.len());
    }
}
