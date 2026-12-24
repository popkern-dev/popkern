//! The quadric pencil `λA + μB`, its characteristic polynomial
//! `det(λA + μB)`, and the search for a degenerate (rank ≤ 3)
//! fiber.
//!
//! Levin's algorithm rests on the fact that the *intersection* of
//! two quadrics `A` and `B` equals the intersection of either one
//! with any other quadric in the pencil (every point on both `A`
//! and `B` satisfies `λA + μB = 0` for all `(λ, μ)`). So we are
//! free to swap one of the originals for a more tractable surface
//! in the pencil — specifically, a *ruled* (rank ≤ 3) quadric:
//! cone, plane pair, doubled plane, or pair of lines.
//!
//! Because each entry of `λA + μB` is linear in `(λ, μ)`, the
//! determinant `det(λA + μB)` is a homogeneous polynomial of total
//! degree 4 in `(λ, μ)`. Its roots `(λᵢ, μᵢ)` are the rank-deficient
//! fibers of the pencil. Generically there are 4 in projective
//! `(λ:μ)`-space; for real-symmetric pencils arising from real
//! quadric surfaces, at least one real root almost always exists
//! (Wang-Goldman-Tu §3 catalogues the failure modes).

use super::quadric::Mat4Sym;
use popkern_math::interval::Interval;
use popkern_math::roots::{Certainty, Roots, real_roots};

const EPS_DET: f64 = 1e-9;

/// Rounding steps an entry of a quadric's matrix may be off by, of the
/// sizes it was worked out from.
const ENTRY_ROUNDING: f64 = 4.0;

/// Two roots beside `λ = ±1` this near, one found in `λ` and one in `1/λ`,
/// are one: the brackets of a double root are this wide.
const SAME_ROOT: f64 = 1e-6;

/// Construct `λ·A + μ·B`.
pub(crate) fn linear_comb(a: &Mat4Sym, b: &Mat4Sym, lambda: f64, mu: f64) -> Mat4Sym {
    let mut out = [[0.0; 4]; 4];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, slot) in row.iter_mut().enumerate() {
            *slot = lambda * a.0[i][j] + mu * b.0[i][j];
        }
    }
    Mat4Sym(out)
}

/// Determinant of a 4×4 matrix via cofactor expansion along row 0.
pub(crate) fn det4(m: &[[f64; 4]; 4]) -> f64 {
    let mut det = 0.0;
    for j in 0..4 {
        let cofactor = minor3x3_det(m, 0, j);
        let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
        det += sign * m[0][j] * cofactor;
    }
    det
}

fn minor3x3_det(m: &[[f64; 4]; 4], skip_row: usize, skip_col: usize) -> f64 {
    let mut sub = [[0.0; 3]; 3];
    let mut ri = 0;
    for (i, row) in m.iter().enumerate() {
        if i == skip_row {
            continue;
        }
        let mut cj = 0;
        for (j, &val) in row.iter().enumerate() {
            if j == skip_col {
                continue;
            }
            sub[ri][cj] = val;
            cj += 1;
        }
        ri += 1;
    }
    sub[0][0] * (sub[1][1] * sub[2][2] - sub[1][2] * sub[2][1])
        - sub[0][1] * (sub[1][0] * sub[2][2] - sub[1][2] * sub[2][0])
        + sub[0][2] * (sub[1][0] * sub[2][1] - sub[1][1] * sub[2][0])
}

/// Coefficients of `det(λA + B)`, ascending in `λ`, as intervals that
/// allow for the rounding the matrices' entries carry. Read backwards they
/// are those of `det(A + μB)` in `μ`.
///
/// The entries of a spatial row or column are of size one, those of the
/// last of the size of the coordinates; a rounding step is counted of the
/// product of the two sizes, not of the entry, which may be the small
/// difference of large numbers.
pub(crate) fn pencil_equation(a: &Mat4Sym, b: &Mat4Sym) -> [Interval; 5] {
    let size = |m: &Mat4Sym| {
        let far = (0..3).map(|i| m.0[i][3].abs()).fold(0.0, f64::max);
        [1.0, 1.0, 1.0, far.max(m.0[3][3].abs().sqrt())]
    };
    let (of_a, of_b) = (size(a), size(b));
    let entry = |i: usize, j: usize| {
        let near = |m: &Mat4Sym, size: &[f64; 4]| {
            let step = ENTRY_ROUNDING * f64::EPSILON * size[i] * size[j];
            Interval::point(m.0[i][j]) + Interval::spanning(-step, step)
        };
        [near(b, &of_b), near(a, &of_a)]
    };
    // Two rows by two (Laplace): each minor a quadratic in λ.
    let minor = |rows: [usize; 2], [p, q]: [usize; 2]| {
        let [r, s] = rows.map(|row| (entry(row, p), entry(row, q)));
        [
            r.0[0] * s.1[0] - r.1[0] * s.0[0],
            r.0[0] * s.1[1] + r.0[1] * s.1[0] - r.1[0] * s.0[1] - r.1[1] * s.0[0],
            r.0[1] * s.1[1] - r.1[1] * s.0[1],
        ]
    };
    let mut equation = [Interval::ZERO; 5];
    for (columns, others, sign) in [
        ([0, 1], [2, 3], 1.0),
        ([0, 2], [1, 3], -1.0),
        ([0, 3], [1, 2], 1.0),
        ([1, 2], [0, 3], 1.0),
        ([1, 3], [0, 2], -1.0),
        ([2, 3], [0, 1], 1.0),
    ] {
        let (upper, lower) = (minor([0, 1], columns), minor([2, 3], others));
        for (i, &u) in upper.iter().enumerate() {
            for (j, &l) in lower.iter().enumerate() {
                equation[i + j] = equation[i + j] + (u * l).scale(sign);
            }
        }
    }
    equation
}

/// The real `λ` with `det(λA + B) = 0`, ascending; none where every `λ`
/// is one, and `λ = ∞` (`A` itself) left out. Roots up to one in size are
/// looked for in `λ` and larger ones in `μ = 1/λ`, so no root is out of
/// reach however small the leading coefficient.
fn pencil_roots(a: &Mat4Sym, b: &Mat4Sym) -> Vec<(f64, Certainty)> {
    let equation = pencil_equation(a, b);
    let mut backwards = equation;
    backwards.reverse();
    let unit = Interval::spanning(-1.0, 1.0);
    let within = |equation: &[Interval]| match real_roots(equation, unit) {
        Ok(Roots::Brackets(found)) => found,
        Ok(Roots::Everywhere) | Err(_) => Vec::new(),
    };
    let near = within(&equation).into_iter();
    let mut roots: Vec<(f64, Certainty)> = near
        .map(|root| (root.place(&equation), root.certainty))
        .collect();
    let known = roots.clone();
    for root in within(&backwards) {
        // `μ = 0`, to rounding, is `A` itself, as every cylinder and cone
        // is a root.
        let mu = root.place(&backwards);
        if root.span.contains_zero() || mu == 0.0 {
            continue;
        }
        // A root at one is found in both.
        let lambda = 1.0 / mu;
        let again = known.iter().any(|(k, _)| (k - lambda).abs() <= SAME_ROOT);
        if !again {
            roots.push((lambda, root.certainty));
        }
    }
    roots.sort_by(|x, y| x.0.total_cmp(&y.0));
    roots
}

/// A degenerate quadric in the pencil, found by zeroing the
/// characteristic polynomial.
#[derive(Copy, Clone, Debug)]
pub(crate) struct DegenerateFiber {
    /// The rank-deficient quadric `λA + μB`.
    pub(crate) quadric: Mat4Sym,
    /// Pencil coordinate `λ`.
    pub(crate) lambda: f64,
    /// Pencil coordinate `μ`.
    pub(crate) mu: f64,
}

/// Search the pencil for a real degenerate fiber. Tries:
///   1. Real roots of `det(λA + B) = 0` in finite λ.
///   2. The fiber `(λ, μ) = (1, 0)` itself (i.e., `A`).
///   3. The fiber `(λ, μ) = (0, 1)` itself (i.e., `B`).
///
/// Returns `None` if no real degenerate fiber exists in the pencil.
pub(crate) fn find_degenerate_fiber(a: &Mat4Sym, b: &Mat4Sym) -> Option<DegenerateFiber> {
    let scale = matrix_norm(&a.0).max(matrix_norm(&b.0)).max(1.0);
    let det_tol = EPS_DET * scale.powi(4);
    for (lambda, certainty) in pencil_roots(a, b) {
        let m = linear_comb(a, b, lambda, 1.0);
        // A proved root is one; a cluster may be a near miss.
        let proved = match certainty {
            Certainty::Simple => true,
            Certainty::Cluster { crosses, .. } => crosses,
        };
        if proved || det4(&m.0).abs() < det_tol {
            return Some(DegenerateFiber {
                quadric: m,
                lambda,
                mu: 1.0,
            });
        }
    }
    if det4(&a.0).abs() < det_tol {
        return Some(DegenerateFiber {
            quadric: *a,
            lambda: 1.0,
            mu: 0.0,
        });
    }
    if det4(&b.0).abs() < det_tol {
        return Some(DegenerateFiber {
            quadric: *b,
            lambda: 0.0,
            mu: 1.0,
        });
    }
    None
}

fn matrix_norm(m: &[[f64; 4]; 4]) -> f64 {
    let mut n = 0.0_f64;
    for row in m.iter() {
        for &v in row {
            n = n.max(v.abs());
        }
    }
    n
}
