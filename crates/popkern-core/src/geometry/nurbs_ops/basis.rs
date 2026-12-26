//! B-spline basis function evaluation: values plus first and second
//! derivatives at a knot span (PK-281 / PK-285).
//!
//! Values come from the standard left/right Cox–de Boor triangle;
//! derivatives from the lower-degree rows via the exact recurrences
//! `N′_i^p = p·(N_i^{p−1}/(k[i+p]−k[i]) − N_{i+1}^{p−1}/(k[i+p+1]−k[i+1]))`
//! (applied once for first, twice for second derivatives), with
//! zero-multiplicity denominators contributing zero. Local index `r`
//! corresponds to global basis index `span - degree + r` throughout.

use super::MAX_DE_BOOR_DEGREE;

/// The Cox–de Boor triangle up to `degree`, returning the final row
/// plus the two lower rows needed for derivative recurrences.
///
/// `rows.0` = degree-p values, `rows.1` = degree-(p−1) row,
/// `rows.2` = degree-(p−2) row (all zero-filled beyond their length;
/// lower rows are the trivial `[1.0]` row when the degree is small).
#[inline(always)]
fn triangle_rows<const N: usize>(
    degree: usize,
    knots: &[f64],
    span: usize,
    t: f64,
) -> ([f64; N], [f64; N], [f64; N]) {
    // The knots the triangle reads, `span + 1 - degree ..= span + degree`.
    let near = &knots[span + 1 - degree..=span + degree];
    debug_assert!(
        degree < N,
        "basis triangle: degree {degree} exceeds its {N} slots"
    );
    let mut values = [0.0; N];
    let mut lower = [0.0; N];
    let mut lower2 = [0.0; N];
    let mut left = [0.0; N];
    let mut right = [0.0; N];

    values[0] = 1.0;
    lower[0] = 1.0;
    lower2[0] = 1.0;
    for j in 1..=degree {
        left[j] = t - near[degree - j];
        right[j] = near[degree + j - 1] - t;
        let mut saved = 0.0;
        for r in 0..j {
            let denom = right[r + 1] + left[j - r];
            let temp = if denom.abs() < 1e-30 {
                0.0
            } else {
                values[r] / denom
            };
            values[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        values[j] = saved;
        if degree >= 2 && j == degree - 2 {
            lower2[..=j].copy_from_slice(&values[..=j]);
        }
        if j == degree - 1 {
            lower[..=j].copy_from_slice(&values[..=j]);
        }
    }
    (values, lower, lower2)
}

/// One derivative-recurrence step: given the degree-`(d−1)` row
/// `low` (local index base `span - (d-1)`), produce the derivative
/// contribution array for degree `d` (local index base `span - d`).
#[inline(always)]
fn derivative_step<const N: usize>(
    d: usize,
    knots: &[f64],
    span: usize,
    low: &[f64; N],
) -> [f64; N] {
    let mut out = [0.0; N];
    if d == 0 {
        return out;
    }
    let df = d as f64;
    // Local index `r` is global `span - d + r`.
    let near = &knots[span - d..=span + d + 1];
    for (r, slot) in out.iter_mut().enumerate().take(d + 1) {
        let mut val = 0.0;
        if r >= 1 {
            let denom = near[r + d] - near[r];
            if denom.abs() > 1e-30 {
                val += low[r - 1] / denom;
            }
        }
        if r < d {
            let denom = near[r + d + 1] - near[r + 1];
            if denom.abs() > 1e-30 {
                val -= low[r] / denom;
            }
        }
        *slot = df * val;
    }
    out
}

/// Basis function values and first derivatives at `t` on `span`.
///
/// Returns `(values, first_derivs)` for local indices `0..=degree`.
#[inline(always)]
pub(crate) fn basis_funs_and_first_derivs<const N: usize>(
    degree: usize,
    knots: &[f64],
    span: usize,
    t: f64,
) -> ([f64; N], [f64; N]) {
    let (values, lower, _) = triangle_rows::<N>(degree, knots, span, t);
    let derivs = derivative_step(degree, knots, span, &lower);
    (values, derivs)
}

/// Slots for the common low-degree basis: zero-filling and returning
/// [`MAX_DE_BOOR_DEGREE`]-slot rows (five arrays zeroed, three
/// returned, per call) outweighed the arithmetic of a degree 1..5
/// evaluation and led every NURBS-heavy profile (PK-1223).
const SMALL_BASIS_SLOTS: usize = 8;

/// `f` over the basis values and first derivatives at `t`, computed in
/// rows sized for `degree` (bit-equal whichever size runs).
pub(crate) fn with_first_derivs<R>(
    degree: usize,
    knots: &[f64],
    span: usize,
    t: f64,
    f: impl FnOnce(&[f64], &[f64]) -> R,
) -> R {
    if degree < SMALL_BASIS_SLOTS {
        // The degree a constant in each arm, its loops unrolled.
        let (n, d): ([f64; SMALL_BASIS_SLOTS], _) = match degree {
            1 => basis_funs_and_first_derivs(1, knots, span, t),
            2 => basis_funs_and_first_derivs(2, knots, span, t),
            3 => basis_funs_and_first_derivs(3, knots, span, t),
            5 => basis_funs_and_first_derivs(5, knots, span, t),
            _ => basis_funs_and_first_derivs(degree, knots, span, t),
        };
        f(&n, &d)
    } else {
        let (n, d) = basis_funs_and_first_derivs::<MAX_DE_BOOR_DEGREE>(degree, knots, span, t);
        f(&n, &d)
    }
}

/// `f` over the basis values, first and second derivatives at `t`, in
/// rows sized for `degree`.
pub(crate) fn with_two_derivs<R>(
    degree: usize,
    knots: &[f64],
    span: usize,
    t: f64,
    f: impl FnOnce(&[f64], &[f64], &[f64]) -> R,
) -> R {
    if degree < SMALL_BASIS_SLOTS {
        let (n, d, dd) = basis_funs_and_two_derivs::<SMALL_BASIS_SLOTS>(degree, knots, span, t);
        f(&n, &d, &dd)
    } else {
        let (n, d, dd) = basis_funs_and_two_derivs::<MAX_DE_BOOR_DEGREE>(degree, knots, span, t);
        f(&n, &d, &dd)
    }
}

/// Basis function values, first, and second derivatives at `t`.
///
/// Second derivatives apply the derivative recurrence twice: the
/// degree-(p−2) row lifts to first derivatives of the degree-(p−1)
/// functions, which lift to second derivatives of the degree-p
/// functions. Degrees 0 and 1 have identically zero second
/// derivatives.
pub(crate) fn basis_funs_and_two_derivs<const N: usize>(
    degree: usize,
    knots: &[f64],
    span: usize,
    t: f64,
) -> ([f64; N], [f64; N], [f64; N]) {
    let (values, lower, lower2) = triangle_rows::<N>(degree, knots, span, t);
    let derivs = derivative_step(degree, knots, span, &lower);
    let mut derivs2 = [0.0; N];
    if degree >= 2 {
        // First derivatives of the degree-(p−1) functions from the
        // degree-(p−2) row, then the same (linear, knots-constant)
        // recurrence lifts them to second derivatives of the degree-p
        // functions — identical index bookkeeping both times.
        let lower_derivs = derivative_step(degree - 1, knots, span, &lower2);
        derivs2 = derivative_step(degree, knots, span, &lower_derivs);
    }
    (values, derivs, derivs2)
}
