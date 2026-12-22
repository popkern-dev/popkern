//! Flat caps: facets whose apex stands almost on their longest edge, and
//! the one edge a refinement may bisect in them.

use popkern_core::geometry::Point3;

/// A facet is a flat cap when its height over its longest edge is under
/// this share of it. A side's bisection halves the height, so a facet
/// reaches it in a few; at a thirty-second the caps beside a blunt
/// corner's strips went unrefined and shaded 1.05 times over their bar.
const FLAT_CAP: f64 = 1.0 / 256.0;

/// The base (as an index `k`, the edge `t[k]`–`t[k + 1]`) of a flat cap:
/// a facet whose apex stands almost on its longest edge, between its
/// ends. Only its base may be bisected: a bisected side leaves a cap of
/// half the height on the same base, its side as long and its normals as
/// far apart, so an angle-picked side was split over and over, towards
/// two points a third of the way along the base, until the growth budget
/// was spent (4,000 coincident facets on a corner cap; PK-1453).
pub(crate) fn flat_cap_base(p: [Point3; 3]) -> Option<usize> {
    let side = |k: usize| p[(k + 1) % 3] - p[k];
    let k = (0..3).max_by(|&a, &b| side(a).length().total_cmp(&side(b).length()))?;
    let base = side(k);
    let (l2, to_apex) = (base.dot(&base), p[(k + 2) % 3] - p[k]);
    if l2 <= 1e-300 {
        return None;
    }
    let foot = to_apex.dot(&base) / l2;
    let height = base.cross(&to_apex).length() / l2;
    // A needle's apex stands over an end of its longest edge, and its
    // short edge is its own to split.
    (height < FLAT_CAP && (0.1..=0.9).contains(&foot)).then_some(k)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(x: f64, y: f64) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    /// The shape repeats under a side's bisection and ends under the
    /// base's, whatever the facet's size.
    #[test]
    fn a_cap_names_its_base_and_a_needle_or_a_compact_facet_none() {
        for size in [1e-6, 1.0, 1e3] {
            let cap = [(0.0, 0.0), (0.66, 0.003), (1.0, 0.0)].map(|(x, y)| at(size * x, size * y));
            assert_eq!(flat_cap_base(cap), Some(2));
            assert_eq!(flat_cap_base([cap[1], cap[2], cap[0]]), Some(1));
            // Its side halved: the far child is a cap of half the height
            // on the same base.
            let mid = cap[0] + (cap[1] - cap[0]) * 0.5;
            assert_eq!(flat_cap_base([cap[0], mid, cap[2]]), Some(2));
            // A needle (a short edge) and a compact facet.
            let needle =
                [(0.0, 0.0), (1.0, 0.0), (1.0, 0.003)].map(|(x, y)| at(size * x, size * y));
            assert_eq!(flat_cap_base(needle), None);
            let compact =
                [(0.0, 0.0), (1.0, 0.0), (0.5, 0.01)].map(|(x, y)| at(size * x, size * y));
            assert_eq!(flat_cap_base(compact), None);
        }
        assert_eq!(flat_cap_base([at(0.0, 0.0); 3]), None);
    }
}
