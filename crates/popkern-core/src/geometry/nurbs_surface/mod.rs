//! NURBS surface evaluation via tensor-product de Boor algorithm.

use crate::geometry::nurbs_ops::{
    DeBoorRatios, Homogeneous, MAX_DE_BOOR_DEGREE, SMALL_DE_BOOR_SLOTS as SMALL_SLOTS, find_span,
};
use crate::geometry::surface::SurfaceEval;
use crate::geometry::{Point3, Vec3};
use serde::{Deserialize, Serialize};

pub mod boundary_conform;
mod degree_and_split;
mod eval_derivs;
mod iso_curve;
mod knot_ops;
mod nearest;
mod periodic_form;
mod projection_seed_cache;
mod sub_patch_hull;
pub use projection_seed_cache::ProjectionSeedField;

/// A Non-Uniform Rational B-Spline surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NurbsSurface {
    /// Polynomial degree in the u direction.
    pub degree_u: usize,
    /// Polynomial degree in the v direction.
    pub degree_v: usize,
    /// Knot vector in the u direction.
    pub knots_u: Vec<f64>,
    /// Knot vector in the v direction.
    pub knots_v: Vec<f64>,
    /// Control point grid, stored u-major: the flat index of grid
    /// position `(i_u, i_v)` is `i_u * num_v + i_v` (v varies fastest).
    /// Length = num_u * num_v.
    pub control_points: Vec<Point3>,
    /// Number of control points in the u direction.
    pub num_u: usize,
    /// Number of control points in the v direction.
    pub num_v: usize,
    /// Weights, one per control point.
    pub weights: Vec<f64>,
}

/// The other end of `range` where `t` is one of its two.
fn other_end(t: f64, (lo, hi): (f64, f64)) -> Option<f64> {
    if t == lo {
        Some(hi)
    } else {
        (t == hi).then_some(lo)
    }
}

impl NurbsSurface {
    /// The foot of `point` on the surface by Gauss-Newton from `seed`
    /// alone: a local projection for a point near one whose foot is
    /// known (a contact walk's stencil beside its centre). Axes clamp as
    /// [`SurfaceEval::closest_point`]'s refinement does; a foot held at a
    /// seam is looked for from the seam's other side too, and the nearer
    /// kept (held there, a foot 3e-7 past the seam was answered on it; and
    /// one followed along an edge over a clamped ball's seam stayed there, up
    /// to 84 mm off, corpus BL-X3 20357). The search is never freed of the seam instead: a
    /// free axis has no cap on its step, and from a point far off the
    /// surface it leapt round the ring without settling. The foot is a
    /// local minimum of the distance, not certified the nearest: the
    /// caller bounds it (PK-1301).
    pub fn closest_point_near(&self, point: &Point3, seed: (f64, f64)) -> Option<(f64, f64)> {
        let search = |seeds: &[(f64, f64)], free: bool| {
            let axes = (free, free);
            crate::geometry::surface::closest_point_from_seeds(self, point, seeds, axes, 3)
        };
        if self.projection_seed_field().is_none() {
            return search(&[seed], true);
        }
        let foot = search(&[seed], false)?;
        let ((u0, u1), (v0, v1)) = self.parameter_range();
        if ![u0, u1].contains(&foot.0) && ![v0, v1].contains(&foot.1) {
            return Some(foot);
        }
        let (across_u, across_v) = (
            other_end(foot.0, (u0, u1)).filter(|&u| self.is_one_place(foot, (u, foot.1))),
            other_end(foot.1, (v0, v1)).filter(|&v| self.is_one_place(foot, (foot.0, v))),
        );
        let seeds: Vec<(f64, f64)> = [
            across_u.map(|u| (u, foot.1)),
            across_v.map(|v| (foot.0, v)),
            across_u.zip(across_v),
        ]
        .into_iter()
        .flatten()
        .collect();
        if seeds.is_empty() {
            return Some(foot);
        }
        let off = |(u, v): (f64, f64)| self.point_at(u, v).distance_to(point);
        let past = search(&seeds, false).filter(|&f| off(f) < off(foot));
        past.or(Some(foot))
    }

    /// Whether `a` and `b` name one place: the two sides of a seam do,
    /// wrapped by the evaluation or closed by the net alone.
    fn is_one_place(&self, a: (f64, f64), b: (f64, f64)) -> bool {
        let gap = self
            .point_at(a.0, a.1)
            .distance_to(&self.point_at(b.0, b.1));
        gap <= crate::resolution::linear()
    }

    /// Knot-span-midpoint + chart-border projection seeds for
    /// multi-sheet closest-point queries (PK-446): every span
    /// midpoint pair plus the chart borders — a border minimum (a rim
    /// point ON the v=1 line of a coiled wall) is farther from every
    /// span MIDPOINT than from the adjacent turn's surface, so
    /// midpoint-only ranking walked the wrong sheet. Returns `None`
    /// for few-span charts (≤5 stations per axis), where a generic
    /// multi-start already covers the basin structure.
    ///
    /// Subsampling is budgeted on the TOTAL pair count (48² = 2304),
    /// not per axis (PK-461): a 26-turn thread-tool wall has ~200
    /// v-spans against 1–3 u-spans, and the old 48-per-axis cap
    /// crushed the v-axis to half-turn seed gaps while using a
    /// fraction of the pair budget. With half-turn gaps the coarse
    /// distance ranking prefers the ADJACENT TURN's same-phase seed
    /// (one pitch away) over the right turn's phase-offset seed (a
    /// cross-coil chord), the Gauss–Newton refinement converges in
    /// the wrong turn's basin, and every consumer of the projection
    /// misreads an on-surface point as ~a pitch off the wall — the
    /// curve-surface validator declined a fully valid 25-turn thread
    /// serve on a phantom 0.747 deviation (the 24-vs-25-turn boundary
    /// was seed-phase stride resonance, not geometry).
    pub fn projection_seeds(&self) -> Option<Vec<(f64, f64)>> {
        let axis_mids = |knots: &[f64]| -> (Vec<f64>, Option<(f64, f64)>) {
            let mut uniq: Vec<f64> = Vec::new();
            for &k in knots {
                if uniq.last().is_none_or(|&last| k > last) {
                    uniq.push(k);
                }
            }
            let mids: Vec<f64> = uniq.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
            let ends = match (uniq.first(), uniq.last()) {
                (Some(&lo), Some(&hi)) => Some((lo, hi)),
                _ => None,
            };
            (mids, ends)
        };
        let subsample = |mids: Vec<f64>, cap: usize| -> Vec<f64> {
            if mids.len() > cap {
                let step = mids.len() as f64 / cap as f64;
                (0..cap).map(|i| mids[(i as f64 * step) as usize]).collect()
            } else {
                mids
            }
        };
        const PAIR_BUDGET: usize = 48 * 48;
        let (mids_u, ends_u) = axis_mids(&self.knots_u);
        let (mids_v, ends_v) = axis_mids(&self.knots_v);
        // Give each axis at least the historical 48, then spend the
        // remaining pair budget on the denser axis.
        let cap_u = (PAIR_BUDGET / mids_v.len().clamp(1, 48)).max(48);
        let cap_v = (PAIR_BUDGET / mids_u.len().clamp(1, 48)).max(48);
        let mut us = subsample(mids_u, cap_u);
        let mut vs = subsample(mids_v, cap_v);
        if let Some((lo, hi)) = ends_u {
            us.insert(0, lo);
            us.push(hi);
        }
        if let Some((lo, hi)) = ends_v {
            vs.insert(0, lo);
            vs.push(hi);
        }
        if us.len() <= 5 && vs.len() <= 5 {
            return None;
        }
        let mut seeds = Vec::with_capacity(us.len() * vs.len());
        for &u in &us {
            for &v in &vs {
                seeds.push((u, v));
            }
        }
        Some(seeds)
    }

    /// Access control point at grid position (i_u, i_v) in the flat array.
    pub(super) fn cp(&self, i_u: usize, i_v: usize) -> &Point3 {
        &self.control_points[i_u * self.num_v + i_v]
    }

    /// Access weight at grid position (i_u, i_v) in the flat array.
    pub(super) fn wt(&self, i_u: usize, i_v: usize) -> f64 {
        self.weights[i_u * self.num_v + i_v]
    }

    /// The same surface with the parameter axes swapped: `S'(u, v) =
    /// S(v, u)`, exactly (degrees, knot vectors and the control grid
    /// transpose; no refit). Transposition reverses the chart
    /// orientation — `∂u' × ∂v' = −(∂u × ∂v)` — so a face that keeps
    /// its material side must flip its stored orientation flag with
    /// it. Introduced for PK-456: surfaces of revolution author their
    /// closed (angle) direction in `u` like every other closed chart
    /// in the kernel.
    pub fn transposed(&self) -> NurbsSurface {
        let mut control_points = Vec::with_capacity(self.control_points.len());
        let mut weights = Vec::with_capacity(self.weights.len());
        for j_v in 0..self.num_v {
            for i_u in 0..self.num_u {
                control_points.push(*self.cp(i_u, j_v));
                weights.push(self.wt(i_u, j_v));
            }
        }
        NurbsSurface {
            degree_u: self.degree_v,
            degree_v: self.degree_u,
            knots_u: self.knots_v.clone(),
            knots_v: self.knots_u.clone(),
            control_points,
            num_u: self.num_v,
            num_v: self.num_u,
            weights,
        }
    }

    /// Evaluate the surface at (u, v) using tensor-product de Boor in
    /// homogeneous coordinates.
    ///
    /// Span-local: a de Boor evaluation at (u, v) only ever reads the
    /// `(degree_u + 1) × (degree_v + 1)` control window around the two
    /// knot spans, so that is all this builds — one `find_span` per
    /// direction, `degree_u + 1` row recursions, one column recursion.
    /// Cost is O((p+1)·(q+1)) regardless of grid size, always
    /// allocation-free (the scratch is bounded by the degree cap, not
    /// by `num_u`/`num_v`), and bit-identical to evaluating the full
    /// grid because [`DeBoorRatios`] runs the same lerps on the
    /// same values in the same order (PK-281; the earlier full-grid
    /// form evaluated every row and discarded all but `degree_u + 1`
    /// intermediates, which is what made `de_boor_1d` dominate the
    /// G2 cube profile at 74/100 samples).
    fn eval_homogeneous(&self, u: f64, v: f64) -> Homogeneous {
        let (u, v) = self.wrap_into_domain(u, v);
        let span_u = find_span(self.degree_u, &self.knots_u, self.num_u, u);
        let span_v = find_span(self.degree_v, &self.knots_v, self.num_v, v);
        let (u, v) = ((span_u, u), (span_v, v));
        match self.degree_u.max(self.degree_v) {
            0..=3 => self.eval_window::<4>(u, v),
            4..SMALL_SLOTS => self.eval_window::<SMALL_SLOTS>(u, v),
            _ => self.eval_window::<MAX_DE_BOOR_DEGREE>(u, v),
        }
    }

    /// The de Boor recursions of [`Self::eval_homogeneous`] at `(span,
    /// parameter)` each way, in `N`-slot scratch: the rows share one set
    /// of ratios.
    fn eval_window<const N: usize>(&self, u: (usize, f64), v: (usize, f64)) -> Homogeneous {
        let (p, q) = (self.degree_u, self.degree_v);
        let mut row = [Homogeneous::ZERO; N];
        let mut column = [Homogeneous::ZERO; N];
        let along_v = DeBoorRatios::<N>::new(q, &self.knots_v, v.0, v.1);
        for (j_u, slot) in column.iter_mut().enumerate().take(p + 1) {
            let first = (u.0 - p + j_u) * self.num_v + v.0 - q;
            let points = &self.control_points[first..=first + q];
            let weights = &self.weights[first..=first + q];
            for ((r, point), &w) in row.iter_mut().zip(points).zip(weights) {
                *r = Homogeneous::from_point_weight(point, w);
            }
            *slot = along_v.blend(&mut row);
        }
        DeBoorRatios::<N>::new(p, &self.knots_u, u.0, u.1).blend(&mut column)
    }
}

impl SurfaceEval for NurbsSurface {
    fn point_at(&self, u: f64, v: f64) -> Point3 {
        self.eval_homogeneous(u, v).to_point3()
    }

    // First partials are exact rational derivatives via the fused
    // basis-contraction evaluation (PK-281) — previously 1e-7 central
    // differences, which cost two full evaluations each and carried
    // ~1e-9 truncation error into every Gauss–Newton projection.
    fn partial_u(&self, u: f64, v: f64) -> Vec3 {
        self.point_and_first_partials(u, v).1
    }

    fn partial_v(&self, u: f64, v: f64) -> Vec3 {
        self.point_and_first_partials(u, v).2
    }

    fn first_partials(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (_, du, dv) = self.point_and_first_partials(u, v);
        (du, dv)
    }

    fn normal_at(&self, u: f64, v: f64) -> Vec3 {
        let (_, du, dv) = self.point_and_first_partials(u, v);
        du.cross(&dv)
    }

    fn parameter_periodicity(&self) -> (Option<f64>, Option<f64>) {
        (self.u_period(), self.v_period())
    }

    fn evaluation_wrap(&self) -> crate::geometry::EvaluationWrap {
        NurbsSurface::evaluation_wrap(self)
    }

    fn parameter_range(&self) -> ((f64, f64), (f64, f64)) {
        let p = self.degree_u;
        let n_u = self.num_u - 1;
        let q = self.degree_v;
        let n_v = self.num_v - 1;
        (
            (self.knots_u[p], self.knots_u[n_u + 1]),
            (self.knots_v[q], self.knots_v[n_v + 1]),
        )
    }

    // Second partials are exact rational derivatives via the fused
    // two-derivative basis contraction (PK-285) — previously 1e-5
    // central differences of point_at (3–5 evaluations each), whose
    // truncation error fed every curvature and G2 metric on NURBS.
    fn second_partial_uu(&self, u: f64, v: f64) -> Vec3 {
        self.point_and_two_partials(u, v).3
    }

    fn second_partial_uv(&self, u: f64, v: f64) -> Vec3 {
        self.point_and_two_partials(u, v).4
    }

    fn second_partial_vv(&self, u: f64, v: f64) -> Vec3 {
        self.point_and_two_partials(u, v).5
    }

    fn closest_point(&self, point: &Point3) -> Option<(f64, f64)> {
        // KNOT-SPAN-AWARE seeding: the generic 5×5 start grid cannot
        // resolve a multi-sheet chart — on a 6.5-turn helical tube
        // wall every start landed in the wrong turn's basin and the
        // projection for a point ON the rim answered a border
        // parameter 6e-2 of surface away (PK-446, the phantom
        // watertightness gap). Seed every knot-span-midpoint pair
        // (subsampled to 48/axis), coarse-select by distance, and
        // Newton-refine only the best few. The seeds' points are the
        // memoized field's (bit-identical; ~2300 evaluations a call on a
        // coil wall's contact search otherwise, PK-1223).
        use crate::geometry::surface::{
            closest_point_from_seed_points, closest_point_gauss_newton,
        };
        match self.projection_seed_field() {
            // Few spans — the generic multi-start already covers the
            // basin structure; keep the tuned path.
            None => closest_point_gauss_newton(self, point),
            Some(f) => {
                closest_point_from_seed_points(self, point, &f.seeds, &f.points, (false, false), 6)
                    .map(|foot| self.nearer_in_spans(point, foot, &f))
            }
        }
    }

    fn bounding_box(
        &self,
        u_range: (f64, f64),
        v_range: (f64, f64),
    ) -> crate::geometry::intersection::surface_subdivision::Aabb {
        use crate::geometry::surface::bounding_box_by_sampling;
        bounding_box_by_sampling(self, u_range, v_range)
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
#[path = "projection_seeds_tests.rs"]
mod projection_seeds_tests;
#[cfg(test)]
#[path = "transpose_tests.rs"]
mod transpose_tests;

#[cfg(test)]
mod eval_span_local_tests;

#[cfg(test)]
mod iso_curve_tests;
