//! Shared NURBS helper types and algorithms reused across curve, surface, and
//! modification operations (knot insertion, removal, degree elevation, splitting).

pub(crate) mod basis;
pub mod degree_elevation;
pub mod knot_insertion;
pub(crate) mod knot_refinement;
pub mod knot_removal;
pub mod splitting;

use crate::geometry::Point3;

/// A point in 4D homogeneous coordinates (wx, wy, wz, w).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Homogeneous {
    pub wx: f64,
    pub wy: f64,
    pub wz: f64,
    pub w: f64,
}

impl Homogeneous {
    /// Nothing, of no weight.
    pub const ZERO: Self = Self {
        wx: 0.0,
        wy: 0.0,
        wz: 0.0,
        w: 0.0,
    };

    pub fn from_point_weight(p: &Point3, w: f64) -> Self {
        Self {
            wx: w * p.x,
            wy: w * p.y,
            wz: w * p.z,
            w,
        }
    }

    pub fn lerp(a: &Self, b: &Self, alpha: f64) -> Self {
        let one_minus = 1.0 - alpha;
        Self {
            wx: one_minus * a.wx + alpha * b.wx,
            wy: one_minus * a.wy + alpha * b.wy,
            wz: one_minus * a.wz + alpha * b.wz,
            w: one_minus * a.w + alpha * b.w,
        }
    }

    pub fn to_point3(self) -> Point3 {
        if self.w.abs() < 1e-30 {
            Point3::new(0.0, 0.0, 0.0)
        } else {
            Point3::new(self.wx / self.w, self.wy / self.w, self.wz / self.w)
        }
    }

    #[allow(dead_code)]
    pub fn to_point3_and_weight(self) -> (Point3, f64) {
        (self.to_point3(), self.w)
    }
}

/// Find the knot span index `k` such that `knots[k] <= t < knots[k+1]`.
///
/// `degree`: spline degree
/// `knots`: knot vector
/// `n_controls`: number of control points
/// `t`: parameter value
///
/// Valid spans are `[degree, n_controls - 1]`. A parameter at or past
/// either end of the domain takes the nearest NON-EMPTY span: a clamped
/// vector's end spans are never empty, but a periodic-form vector keeps
/// its seam knot at multiplicity `degree` (PK-890), so its last span
/// `[knots[n], knots[n + 1]]` is empty, and evaluating the domain end
/// there read every derivative as zero (PK-893: a periodic G2 ring's
/// u-partial was 0 at u = 1).
pub(crate) fn find_span(degree: usize, knots: &[f64], n_controls: usize, t: f64) -> usize {
    let n = n_controls - 1;

    // Clamp to valid range
    if t >= knots[n + 1] {
        let mut k = n;
        while k > degree && knots[k] >= knots[k + 1] {
            k -= 1;
        }
        return k;
    }
    if t <= knots[degree] {
        let mut k = degree;
        while k < n && knots[k] >= knots[k + 1] {
            k += 1;
        }
        return k;
    }

    // Binary search
    let mut low = degree;
    let mut high = n + 1;
    let mut mid = (low + high) / 2;
    while t < knots[mid] || t >= knots[mid + 1] {
        if t < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    mid
}

/// Maximum NURBS degree supported by the stack-allocated de Boor
/// scratch buffer. Practical NURBS curves and surfaces in popkern
/// stay well below this — sweep spines are typically degree 3, G2
/// fillet cross-sections are degree 5, and STEP exchange rarely
/// exceeds degree 7. Raising this bumps every de Boor call's stack
/// footprint by 32 bytes per slot.
pub(crate) const MAX_DE_BOOR_DEGREE: usize = 32;

/// 1D de Boor evaluation in homogeneous coordinates.
///
/// `degree`: spline degree (must be < [`MAX_DE_BOOR_DEGREE`])
/// `knots`: knot vector
/// `homogeneous_points`: homogeneous control points
/// `t`: parameter value
///
/// Uses a fixed-size on-stack scratch buffer so point evaluation is
/// allocation-free. Prefer [`de_boor_1d_points`] when the caller has
/// `&[Point3]` and `&[f64]` — it avoids the `Vec<Homogeneous>` temp
/// the caller would otherwise have to build.
pub(crate) fn de_boor_1d(
    degree: usize,
    knots: &[f64],
    homogeneous_points: &[Homogeneous],
    t: f64,
) -> Homogeneous {
    debug_assert!(
        degree < MAX_DE_BOOR_DEGREE,
        "de_boor_1d: degree {degree} exceeds MAX_DE_BOOR_DEGREE {MAX_DE_BOOR_DEGREE}"
    );
    let n = homogeneous_points.len();
    let k = find_span(degree, knots, n, t);

    de_boor_scratch(degree, knots, k - degree, t, |j| {
        homogeneous_points[k - degree + j]
    })
}

/// 1D de Boor evaluation directly from Cartesian control points
/// plus weights.
///
/// Does the homogeneous conversion on-the-fly into the stack scratch
/// buffer, so the caller never materialises a `Vec<Homogeneous>`.
/// Called from the NurbsCurve hot path (`point_at`) where every
/// avoided allocation shows up in profiling.
pub(crate) fn de_boor_1d_points(
    degree: usize,
    knots: &[f64],
    control_points: &[Point3],
    weights: &[f64],
    t: f64,
) -> Homogeneous {
    debug_assert!(
        degree < MAX_DE_BOOR_DEGREE,
        "de_boor_1d_points: degree {degree} exceeds MAX_DE_BOOR_DEGREE {MAX_DE_BOOR_DEGREE}"
    );
    debug_assert_eq!(
        control_points.len(),
        weights.len(),
        "de_boor_1d_points: control_points and weights length mismatch"
    );
    let n = control_points.len();
    let k = find_span(degree, knots, n, t);

    de_boor_scratch(degree, knots, k - degree, t, |j| {
        Homogeneous::from_point_weight(&control_points[k - degree + j], weights[k - degree + j])
    })
}

/// Scratch slots for the common low-degree evaluation: zero-filling the
/// full [`MAX_DE_BOOR_DEGREE`] buffer (1 KiB) on every evaluation was a
/// measurable share of curve evaluation on degree-1..5 curves.
pub(crate) const SMALL_DE_BOOR_SLOTS: usize = 8;

/// The ratios a de Boor recursion of one degree, span and parameter
/// blends by: worked out once, they serve every row of a surface's window
/// (a division each, repeated for every row they took longer than the
/// blends). `N` slots, `degree < N`.
pub(crate) struct DeBoorRatios<const N: usize> {
    degree: usize,
    /// `[r][j]`: how far `t` lies along the knots point `j` spans at level
    /// `r`.
    ratios: [[f64; N]; N],
}

impl<const N: usize> DeBoorRatios<N> {
    /// For `t` in `span`, whose window is points `span - degree ..= span`.
    #[inline(always)]
    pub(crate) fn new(degree: usize, knots: &[f64], span: usize, t: f64) -> Self {
        debug_assert!(degree < N, "de Boor: degree {degree} exceeds {N} slots");
        let near = &knots[span - degree..=span + degree];
        let mut ratios = [[0.0; N]; N];
        for r in 1..=degree {
            for j in r..=degree {
                let denom = near[j + degree - r + 1] - near[j];
                ratios[r][j] = if denom.abs() < 1e-30 {
                    0.0
                } else {
                    (t - near[j]) / denom
                };
            }
        }
        Self { degree, ratios }
    }

    /// The curve point of the window's points `d`, spending them.
    #[inline(always)]
    pub(crate) fn blend(&self, d: &mut [Homogeneous; N]) -> Homogeneous {
        for r in 1..=self.degree {
            for j in (r..=self.degree).rev() {
                d[j] = Homogeneous::lerp(&d[j - 1], &d[j], self.ratios[r][j]);
            }
        }
        d[self.degree]
    }
}

/// The de Boor recursion over the `degree + 1` window points `point(j)`
/// (global index `base + j`), in a stack scratch sized for `degree`.
/// One arithmetic sequence for every caller, so results are bit-equal
/// whichever scratch size runs.
fn de_boor_scratch(
    degree: usize,
    knots: &[f64],
    base: usize,
    t: f64,
    point: impl Fn(usize) -> Homogeneous,
) -> Homogeneous {
    if degree < SMALL_DE_BOOR_SLOTS {
        de_boor_window::<SMALL_DE_BOOR_SLOTS>(degree, knots, base, t, point)
    } else {
        de_boor_window::<MAX_DE_BOOR_DEGREE>(degree, knots, base, t, point)
    }
}

/// [`de_boor_scratch`] with an `N`-slot scratch (`degree < N`).
fn de_boor_window<const N: usize>(
    degree: usize,
    knots: &[f64],
    base: usize,
    t: f64,
    point: impl Fn(usize) -> Homogeneous,
) -> Homogeneous {
    let mut d = [Homogeneous::ZERO; N];
    for (j, slot) in d.iter_mut().take(degree + 1).enumerate() {
        *slot = point(j);
    }
    DeBoorRatios::<N>::new(degree, knots, base + degree, t).blend(&mut d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Point3;

    #[test]
    fn homogeneous_zero_weight_returns_origin() {
        let h = Homogeneous {
            wx: 1.0,
            wy: 2.0,
            wz: 3.0,
            w: 0.0, // zero weight
        };
        let p = h.to_point3();
        assert_eq!(p.x, 0.0);
        assert_eq!(p.y, 0.0);
        assert_eq!(p.z, 0.0);
    }

    #[test]
    fn de_boor_with_repeated_knots() {
        // Degree 2, knots = [0,0,0,0,0,0] (all same) => denom = 0 => alpha = 0
        // This is degenerate but shouldn't panic
        let pts = vec![
            Homogeneous::from_point_weight(&Point3::new(0.0, 0.0, 0.0), 1.0),
            Homogeneous::from_point_weight(&Point3::new(1.0, 0.0, 0.0), 1.0),
            Homogeneous::from_point_weight(&Point3::new(2.0, 0.0, 0.0), 1.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let result = de_boor_1d(2, &knots, &pts, 0.0);
        // Should not panic; result is some point
        assert!(result.w.is_finite());
    }
}
