//! The dual-jet patch's point and first partials in one pass (PK-1284).
//!
//! `point_at`, `partial_u` and `partial_v` each recompute both
//! directions' Bernstein bases and every activated corner's rational
//! blend: the G2 block's corner pieces spent three quarters of a
//! corpus scene there, every Newton step, quadrature point and gap
//! reading asking for all three at one place. One pass reads the bases
//! and each corner's blend ratios once and accumulates the three sums in exactly the
//! order and form of the separate calls (the point's factored inner `v`
//! sum, rows of zero `u` weight skipped; each partial's per-cell product
//! rule), so each result equals its own call bit for bit.

use super::{CornerBlend, RectangularGregoryBiNonicDualJet, claim_pair, dual_jet_cell_of};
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
        let blends = [0, 1, 2, 3].map(|c| {
            let block = self.corners[c].as_ref()?;
            Some((block, CornerBlend::at(c, u, v)))
        });
        // Four lanes a sum, the last idle: the compiler takes them in
        // pairs, which it does not take three coordinates in.
        let (mut point, mut du, mut dv) = ([0.0; 4], [0.0; 4], [0.0; 4]);
        for i in 0..10 {
            let (bu_i, bu_prime_i) = (bu[i], bu_prime[i]);
            // The rows holding blended cells.
            let blended = matches!(i, 1 | 2 | 7 | 8);
            let mut inner = [0.0; 4];
            for (j, plain) in self.grid[i].iter().enumerate() {
                let (w_u, w_v) = (bu_prime_i * bv[j], bu_i * bv_prime[j]);
                let jet = match blended {
                    true => dual_jet_cell_of(i, j).and_then(|(corner, cell)| {
                        let (block, blend) = blends[corner].as_ref()?;
                        Some(blend.first(claim_pair(block, cell)))
                    }),
                    false => None,
                };
                let Some((q, dq_du, dq_dv)) = jet else {
                    // A plain cell does not move with the parameters.
                    let p = [plain.x, plain.y, plain.z, 0.0];
                    for k in 0..4 {
                        inner[k] += p[k] * bv[j];
                        du[k] += w_u * p[k];
                        dv[k] += w_v * p[k];
                    }
                    continue;
                };
                let w = bu_i * bv[j];
                let p = [q.x, q.y, q.z, 0.0];
                let (along_u, along_v) = (
                    [dq_du.x, dq_du.y, dq_du.z, 0.0],
                    [dq_dv.x, dq_dv.y, dq_dv.z, 0.0],
                );
                for k in 0..4 {
                    inner[k] += p[k] * bv[j];
                    du[k] += w_u * p[k] + w * along_u[k];
                    dv[k] += w_v * p[k] + w * along_v[k];
                }
            }
            if bu_i != 0.0 {
                for k in 0..4 {
                    point[k] += inner[k] * bu_i;
                }
            }
        }
        (
            Point3::new(point[0], point[1], point[2]),
            Vec3::new(du[0], du[1], du[2]),
            Vec3::new(dv[0], dv[1], dv[2]),
        )
    }
}

#[cfg(test)]
#[path = "rectangular_binonic_dual_jet_fused_tests.rs"]
mod tests;
