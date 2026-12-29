//! Two pieces from one place to another with nothing between them.
//!
//! Where an edge dips through a surface by less than the resolution beside a
//! place the faces touch in, two arms leave the touch and both end at the one
//! place the edge meets the surface. The area between them is an overlap no
//! deeper than the resolution: the faces lie on each other there, and neither
//! arm parts anything (corpus PW-V 10437: two arms 6e-6 long, 3e-6 apart over
//! a gap of 2e-9).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::SurfaceEval as _;

use super::Side;
use super::trimmed::Trimmed;

/// Places along two pieces the way between them is read at, and across it.
const ALONG: usize = 8;
const ACROSS: usize = 4;

/// Takes out of `kept` both pieces of every pair that end on the same two
/// places and hold nothing between them deeper than `reach`.
pub(super) fn drop_shallow_lenses(kept: &mut [Trimmed], sides: [Side<'_>; 2], reach: f64) {
    let all = |kept: &[Trimmed]| -> Vec<(usize, usize)> {
        let pieces = kept.iter().enumerate();
        pieces
            .flat_map(|(i, t)| (0..t.kept.len()).map(move |j| (i, j)))
            .collect()
    };
    loop {
        let at = all(kept);
        let piece = |(i, j): (usize, usize)| &kept[i].kept[j];
        let lens = at.iter().enumerate().find_map(|(n, &a)| {
            let mate = at[n + 1..]
                .iter()
                .find(|&&b| holds_nothing((piece(a), piece(b)), sides, reach))?;
            Some((a, *mate))
        });
        let Some((a, b)) = lens else {
            return;
        };
        // The later first: the other keeps its place.
        for (i, j) in [b, a] {
            kept[i].kept.remove(j);
        }
    }
}

/// Whether the two run between the same two places and the surfaces stand
/// within `reach` of each other everywhere between them.
fn holds_nothing(
    (a, b): (&CurveOnSurface, &CurveOnSurface),
    sides: [Side<'_>; 2],
    reach: f64,
) -> bool {
    let at = |c: &CurveOnSurface, s: f64| {
        let (t0, t1) = c.curve_3d.parameter_range();
        c.curve_3d.point_at(t0 + (t1 - t0) * s)
    };
    let one = |p: Point3, q: Point3| p.distance_to(&q) <= reach;
    let [a0, a1, b0, b1] = [at(a, 0.0), at(a, 1.0), at(b, 0.0), at(b, 1.0)];
    if one(a0, a1) {
        return false;
    }
    let turned = match (one(a0, b0) && one(a1, b1), one(a0, b1) && one(a1, b0)) {
        (true, _) => false,
        (_, true) => true,
        _ => return false,
    };
    let gap = |p: Point3| {
        let [on, other] = sides.map(|s| s.surface);
        let (u, v) = on.closest_point(&p)?;
        let q = on.point_at(u, v);
        let (u, v) = other.closest_point(&q)?;
        Some(other.point_at(u, v).distance_to(&q))
    };
    (1..ALONG).all(|k| {
        let s = k as f64 / ALONG as f64;
        let (p, q) = (at(a, s), at(b, if turned { 1.0 - s } else { s }));
        (1..ACROSS).all(|j| {
            let between = p + (q - p) * (j as f64 / ACROSS as f64);
            gap(between).is_some_and(|g| g <= reach)
        })
    })
}
