//! The dual-jet patch's point and first partials in one pass (PK-1284).
//!
//! `point_at`, `partial_u` and `partial_v` each recompute both
//! directions' Bernstein bases and every activated corner's rational
//! blend: the G2 block's corner pieces spent three quarters of a
//! corpus scene there, every Newton step, quadrature point and gap
//! reading asking for all three at one place. One pass reads the bases
//! and each blend once and accumulates the three sums in exactly the
//! order and form of the separate calls (the point's factored inner `v`
//! sum, rows of zero `u` weight skipped; each partial's per-cell product
//! rule), so each result equals its own call bit for bit.

use super::{RectangularGregoryBiNonicDualJet, blend_jet};
use crate::geometry::gregory::bernstein_binonic::{
    bernstein_binonic_all, bernstein_binonic_deriv_all,
};
use crate::geometry::{Point3, Vec3};

impl RectangularGregoryBiNonicDualJet {
    /// The point and both first partials at `(u, v)`, each equal bit
    /// for bit to [`Self::point_at`], [`Self::partial_u`] and
    /// [`Self::partial_v`].
    pub fn point_and_first_partials(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let (bu, bu_prime) = (bernstein_binonic_all(u), bernstein_binonic_deriv_all(u));
        let (bv, bv_prime) = (bernstein_binonic_all(v), bernstein_binonic_deriv_all(v));
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let mut point = Point3::new(0.0, 0.0, 0.0);
        let (mut du, mut dv) = (zero, zero);
        for i in 0..10 {
            let (bu_i, bu_prime_i) = (bu[i], bu_prime[i]);
            let mut inner = Point3::new(0.0, 0.0, 0.0);
            for j in 0..10 {
                let (bv_j, bv_prime_j) = (bv[j], bv_prime[j]);
                let (p, dp_du, dp_dv) = match self.active_cell(i, j) {
                    Some((corner, cell, block)) => {
                        let jet = blend_jet(block, cell, corner, u, v);
                        (jet.q, jet.du, jet.dv)
                    }
                    None => (self.grid[i][j], zero, zero),
                };
                inner.x += p.x * bv_j;
                inner.y += p.y * bv_j;
                inner.z += p.z * bv_j;
                let w = bu_i * bv_j;
                let w_u = bu_prime_i * bv_j;
                du = du
                    + Vec3::new(
                        w_u * p.x + w * dp_du.x,
                        w_u * p.y + w * dp_du.y,
                        w_u * p.z + w * dp_du.z,
                    );
                let w_v = bu_i * bv_prime_j;
                dv = dv
                    + Vec3::new(
                        w_v * p.x + w * dp_dv.x,
                        w_v * p.y + w * dp_dv.y,
                        w_v * p.z + w * dp_dv.z,
                    );
            }
            if bu_i != 0.0 {
                point.x += inner.x * bu_i;
                point.y += inner.y * bu_i;
                point.z += inner.z * bu_i;
            }
        }
        (point, du, dv)
    }
}

#[cfg(test)]
#[path = "rectangular_binonic_dual_jet_fused_tests.rs"]
mod tests;
