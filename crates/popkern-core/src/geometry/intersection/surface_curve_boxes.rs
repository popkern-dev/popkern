//! Boxes of a curve's pieces, and whether a piece meets one.

use crate::geometry::Point3;
use crate::geometry::curve::CurveEval;
use crate::geometry::nurbs_curve::NurbsCurve;

/// Compute AABB for a NURBS curve by sampling a set of points.
pub(super) fn curve_aabb(nurbs: &NurbsCurve, t_range: (f64, f64)) -> (Point3, Point3) {
    let n_samples = 16;
    let (t0, t1) = t_range;
    let mut p = nurbs.point_at(t0);
    let mut bmin = p;
    let mut bmax = p;
    for i in 1..=n_samples {
        let frac = i as f64 / n_samples as f64;
        p = nurbs.point_at(t0 + frac * (t1 - t0));
        if p.x < bmin.x {
            bmin.x = p.x;
        }
        if p.y < bmin.y {
            bmin.y = p.y;
        }
        if p.z < bmin.z {
            bmin.z = p.z;
        }
        if p.x > bmax.x {
            bmax.x = p.x;
        }
        if p.y > bmax.y {
            bmax.y = p.y;
        }
        if p.z > bmax.z {
            bmax.z = p.z;
        }
    }
    (bmin, bmax)
}

/// A box containing the single-span rational Bezier `seg` (positive
/// weights): the union of its control hulls after splitting it into
/// `BEZIER_HULL_PIECES` by de Casteljau in homogeneous form. A sampled
/// box is not a bound: a segment bulges past it by up to the stations'
/// sagitta, and a near-tangent crossing pair there was culled (PK-791:
/// a NURBS circle 0.999 r from a plane lost both crossings in 12 of 30
/// start phases). The split hulls converge on the true box
/// quadratically, so the bound costs little extra culling. `None` for
/// a curve that is not one positive-weight span.
pub(super) fn bezier_hull_box(seg: &NurbsCurve) -> Option<(Point3, Point3)> {
    const BEZIER_HULL_PIECES: usize = 4;
    let p = seg.degree;
    if seg.control_points.len() != p + 1 || seg.weights.iter().any(|&w| w <= 0.0) {
        return None;
    }
    let mut pieces: Vec<Vec<[f64; 4]>> = vec![
        seg.control_points
            .iter()
            .zip(&seg.weights)
            .map(|(c, &w)| [c.x * w, c.y * w, c.z * w, w])
            .collect(),
    ];
    while pieces.len() < BEZIER_HULL_PIECES {
        let mut next = Vec::with_capacity(2 * pieces.len());
        for poly in pieces {
            let (mut left, mut right) = (Vec::with_capacity(p + 1), vec![[0.0; 4]; p + 1]);
            let mut row = poly;
            for level in 0..=p {
                left.push(row[0]);
                right[p - level] = row[row.len() - 1];
                row = row
                    .windows(2)
                    .map(|w| std::array::from_fn(|i| 0.5 * (w[0][i] + w[1][i])))
                    .collect();
            }
            next.push(left);
            next.push(right);
        }
        pieces = next;
    }
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for h in pieces.iter().flatten() {
        let q = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        lo = Point3::new(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = Point3::new(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    Some((lo, hi))
}

/// Check AABB overlap with a tolerance margin.
/// Whether the straight segment `a`→`b` meets the box `[lo, hi]`
/// grown by `margin` (slab test). Exact for a segment, where the
/// segment's own AABB is a gross over-approximation: a diagonal
/// classification ray spans a box that overlaps EVERY cell of a
/// thread face, and each overlap paid span refinement and Newton
/// seeding (PK-513).
pub(super) fn segment_meets_box(
    a: &Point3,
    b: &Point3,
    lo: &Point3,
    hi: &Point3,
    margin: f64,
) -> bool {
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (p, d, l, h) in [
        (a.x, b.x - a.x, lo.x - margin, hi.x + margin),
        (a.y, b.y - a.y, lo.y - margin, hi.y + margin),
        (a.z, b.z - a.z, lo.z - margin, hi.z + margin),
    ] {
        if d.abs() < 1e-300 {
            if p < l || p > h {
                return false;
            }
            continue;
        }
        let (mut ta, mut tb) = ((l - p) / d, (h - p) / d);
        if ta > tb {
            std::mem::swap(&mut ta, &mut tb);
        }
        t0 = t0.max(ta);
        t1 = t1.min(tb);
        if t0 > t1 {
            return false;
        }
    }
    true
}

pub(super) fn aabb_overlap(
    a_min: &Point3,
    a_max: &Point3,
    b_min: &Point3,
    b_max: &Point3,
    margin: f64,
) -> bool {
    a_min.x - margin <= b_max.x
        && a_max.x + margin >= b_min.x
        && a_min.y - margin <= b_max.y
        && a_max.y + margin >= b_min.y
        && a_min.z - margin <= b_max.z
        && a_max.z + margin >= b_min.z
}
