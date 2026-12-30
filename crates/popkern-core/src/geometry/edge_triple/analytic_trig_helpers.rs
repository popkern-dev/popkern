//! Shared helpers for the trig-pair analytic dispatch.

use popkern_math::PortableMath;

/// Decompose a 2×2 matrix `M = [[a, b], [c, d]]` such that
///
/// ```text
/// M · (cos α, sin α) = R(rotation) · (u_radius · cos β, v_radius · sin β)
/// ```
///
/// for **all** `α`, where `β = α − phase` is a phase-shifted
/// parameter. Returns `(u_radius, v_radius, rotation, phase)`.
///
/// This is the parameterisation-preserving form of the 2×2 SVD
/// `M = U · Σ · Vᵀ`:
/// - `R(rotation) = U` is the left singular vector frame,
/// - `R(phase)ᵀ = Vᵀ` is the right singular vector frame,
/// - `(u_radius, v_radius)` are the singular values, signed if `det M < 0`
///   (the reflection part of `U` is absorbed into a negative
///   `v_radius` so callers can still treat `R(rotation)` as a
///   proper rotation).
///
/// Consumers building a `Pcurve::elliptical(center, u_r, v_r, rot,
/// start_angle, end_angle, t_start, t_end)` from this output should
/// pass `start_angle = α_start − phase` and `end_angle = α_end − phase`
/// so that the pcurve evaluates to `M · (cos α, sin α)` at
/// parameter `α`. If a caller assumed `phase = 0` (earlier code
/// path), they got correct output only when the matrix's columns
/// were already perpendicular and `m11 ≥ m22` with positive
/// determinant — the fix surfaces the bug for all other inputs.
///
/// `M` is the sum of a scaled rotation (length `q`, angle `turn`) and a
/// scaled reflection (length `r`, angle `mirror`), and its singular values
/// are `q + r` and `q - r`. The eigenvalues of `MᵀM` give the same through
/// the root of a difference of squares, which for a circle is a difference
/// of equal numbers: its radii came out 1.2e-8 apart from the circle's.
///
/// Where one of the two parts is rounding only, its angle is noise: the
/// phase is then zero, so a pcurve keeps its curve's own angle.
pub(crate) fn decompose_2x2(a: f64, b: f64, c: f64, d: f64) -> (f64, f64, f64, f64) {
    let (e, h) = (0.5 * (a + d), 0.5 * (c - b));
    let (f, g) = (0.5 * (a - d), 0.5 * (c + b));
    let q = (e * e + h * h).sqrt();
    let r = (f * f + g * g).sqrt();
    let (mut turn, mut mirror) = (h.patan2(e), g.patan2(f));
    let noise = 8.0 * f64::EPSILON * (q + r);
    if r <= noise {
        mirror = turn;
    } else if q <= noise {
        turn = mirror;
    }
    (q + r, q - r, 0.5 * (turn + mirror), 0.5 * (mirror - turn))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How far the ellipse of `m`'s parts strays from `m` itself, over a turn.
    fn strays([a, b, c, d]: [f64; 4]) -> f64 {
        let (u, v, rotation, phase) = decompose_2x2(a, b, c, d);
        (0..64)
            .map(|k| {
                let at = f64::from(k) * std::f64::consts::TAU / 64.0;
                let (x, y) = (u * (at - phase).cos(), v * (at - phase).sin());
                let (cr, sr) = (rotation.cos(), rotation.sin());
                let dx = x * cr - y * sr - (a * at.cos() + b * at.sin());
                let dy = x * sr + y * cr - (c * at.cos() + d * at.sin());
                dx.hypot(dy)
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_circle_keeps_its_radius_however_its_plane_is_turned() {
        let radius = 3f64.sqrt();
        for k in 0..500 {
            let turn = 0.0137 * f64::from(k);
            let (s, c) = turn.sin_cos();
            for side in [1.0, -1.0] {
                // Entries off by rounding, as a turned plane's are.
                let off = 1.0 + f64::from(k % 5 - 2) * f64::EPSILON;
                let m = [
                    radius * c * off,
                    -side * radius * s,
                    radius * s,
                    side * radius * c * off,
                ];
                let (u, v, _, phase) = decompose_2x2(m[0], m[1], m[2], m[3]);
                assert!((u - radius).abs() < 4e-15, "turn {turn}: {u}");
                assert!((v - side * radius).abs() < 4e-15, "turn {turn}: {v}");
                assert!(phase.abs() < 1e-15, "turn {turn}: phase {phase}");
                assert!(strays(m) < 1e-14, "turn {turn}: {}", strays(m));
            }
        }
    }

    #[test]
    fn an_ellipse_a_line_and_a_point_are_kept() {
        for m in [
            [3.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 3.0],
            [-3.0, 0.0, 0.0, -1.0],
            [0.3, -1.7, 2.2, 0.4],
            [0.3, 1.7, 2.2, 0.4],
            [1.0, 2.0, 2.0, 4.0],
            [1.0, 0.0, 0.0, 1.0 + 1e-9],
            [0.0; 4],
        ] {
            assert!(strays(m) < 1e-14, "{m:?}: {}", strays(m));
            let (u, v, ..) = decompose_2x2(m[0], m[1], m[2], m[3]);
            assert!(u >= v.abs(), "{m:?}: {u} {v}");
        }
    }
}
