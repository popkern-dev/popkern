//! How a dual-jet corner's cells blend their two claims: the rational
//! weights, a cell's full second-order jet, and the first-order form
//! whose ratios a corner's four cells share.

use super::{DUAL_JET_CORNER_POSITIONS, DualJetCell, DualJetCorner};
use crate::geometry::{Point3, Vec3};

/// Quadrant weights for a corner: `wu` vanishes on the u-constant
/// boundary through it, `wv` on the v-constant one. `du`/`dv` are
/// the parameter-derivative signs of `wu`/`wv`.
#[inline]
pub(super) fn corner_weights(corner: usize, u: f64, v: f64) -> (f64, f64, f64, f64) {
    let (ic, jc) = DUAL_JET_CORNER_POSITIONS[corner];
    let (wu, du) = if ic == 0 { (u, 1.0) } else { (1.0 - u, -1.0) };
    let (wv, dv) = if jc == 0 { (v, 1.0) } else { (1.0 - v, -1.0) };
    (wu, du, wv, dv)
}

#[inline]
pub(super) fn claim_pair(block: &DualJetCorner, cell: DualJetCell) -> (Point3, Point3) {
    match cell {
        DualJetCell::Cell11 => block.cell_11,
        DualJetCell::Cell12 => block.cell_12,
        DualJetCell::Cell21 => block.cell_21,
        DualJetCell::Cell22 => block.cell_22,
    }
}

/// Blend jet at one cell: value plus first and second parameter
/// derivatives of `Q(u,v) = (wv²·P_u + wu²·P_v) / (wu² + wv²)`.
///
/// With `s = wu²`, `t = wv²`, `D = s + t`, `Δ = P_v − P_u`:
///
/// ```text
/// Q      = P_u + (s/D)·Δ
/// ∂u Q   =  2·wu·du · t·Δ / D²          (zero on both boundaries)
/// ∂v Q   = −2·wv·dv · s·Δ / D²
/// ∂uu Q  =  2·t·Δ·(D − 4s) / D³
/// ∂uv Q  =  4·wu·du·wv·dv·Δ·(s − t) / D³
/// ∂vv Q  = −2·s·Δ·(D − 4t) / D³
/// ```
///
/// Every derivative carries `Δ`, so equal claims short-circuit to
/// the plain cell (bit-identical to the un-promoted patch). At the
/// corner (`D` below the guard) the value takes the pair midpoint
/// and derivatives are zero. Every blended cell's Bernstein factor
/// vanishes at least quadratically there, so the position and first
/// partials are unaffected. The twist `S_uv` reads the `(1,1)` cell
/// through `B₁′(0)² = 81`, however, so at the corner point it takes
/// the midpoint claim. The true twist is direction-dependent there:
/// its limit is `P_u` along the u-constant boundary and `P_v` along
/// the v-constant one (see `boundary_surrogate`).
pub(super) struct BlendJet {
    pub(super) q: Point3,
    pub(super) du: Vec3,
    pub(super) dv: Vec3,
    pub(super) duu: Vec3,
    pub(super) duv: Vec3,
    pub(super) dvv: Vec3,
}

#[inline]
pub(super) fn blend_jet(
    block: &DualJetCorner,
    cell: DualJetCell,
    corner: usize,
    u: f64,
    v: f64,
) -> BlendJet {
    let (p_u, p_v) = claim_pair(block, cell);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let delta = p_v - p_u;
    if delta.length_squared() == 0.0 {
        return BlendJet {
            q: p_u,
            du: zero,
            dv: zero,
            duu: zero,
            duv: zero,
            dvv: zero,
        };
    }
    let (wu, du_sign, wv, dv_sign) = corner_weights(corner, u, v);
    let (s, t) = (wu * wu, wv * wv);
    let d = s + t;
    if d < 1e-30 {
        return BlendJet {
            q: Point3::new(
                0.5 * (p_u.x + p_v.x),
                0.5 * (p_u.y + p_v.y),
                0.5 * (p_u.z + p_v.z),
            ),
            du: zero,
            dv: zero,
            duu: zero,
            duv: zero,
            dvv: zero,
        };
    }
    let d2 = d * d;
    let d3 = d2 * d;
    BlendJet {
        q: Point3::new(
            p_u.x + (s / d) * delta.x,
            p_u.y + (s / d) * delta.y,
            p_u.z + (s / d) * delta.z,
        ),
        du: delta * (2.0 * wu * du_sign * t / d2),
        dv: delta * (-2.0 * wv * dv_sign * s / d2),
        duu: delta * (2.0 * t * (d - 4.0 * s) / d3),
        duv: delta * (4.0 * wu * du_sign * wv * dv_sign * (s - t) / d3),
        dvv: delta * (-2.0 * s * (d - 4.0 * t) / d3),
    }
}

/// A corner's blend at one place, to first order: the ratios of
/// [`blend_jet`] its four cells share, worked out once.
pub(super) struct CornerBlend {
    /// `(s/D, ∂u's factor of Δ, ∂v's)`; `None` at the corner itself.
    ratios: Option<(f64, f64, f64)>,
}

impl CornerBlend {
    pub(super) fn at(corner: usize, u: f64, v: f64) -> Self {
        let (wu, du_sign, wv, dv_sign) = corner_weights(corner, u, v);
        let (s, t) = (wu * wu, wv * wv);
        let d = s + t;
        let d2 = d * d;
        Self {
            ratios: (d >= 1e-30).then(|| {
                (
                    s / d,
                    2.0 * wu * du_sign * t / d2,
                    -2.0 * wv * dv_sign * s / d2,
                )
            }),
        }
    }

    /// A cell's value and first derivatives, as [`blend_jet`] gives them.
    #[inline(always)]
    pub(super) fn first(&self, (p_u, p_v): (Point3, Point3)) -> (Point3, Vec3, Vec3) {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let delta = p_v - p_u;
        match self.ratios {
            _ if delta.length_squared() == 0.0 => (p_u, zero, zero),
            Some((share, along_u, along_v)) => (
                Point3::new(
                    p_u.x + share * delta.x,
                    p_u.y + share * delta.y,
                    p_u.z + share * delta.z,
                ),
                delta * along_u,
                delta * along_v,
            ),
            None => (
                Point3::new(
                    0.5 * (p_u.x + p_v.x),
                    0.5 * (p_u.y + p_v.y),
                    0.5 * (p_u.z + p_v.z),
                ),
                zero,
                zero,
            ),
        }
    }
}
