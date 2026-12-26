//! Precomputed frame, feasibility root-finding, branch sampling, and
//! serving verification for the plane×torus spiric solver — split
//! from [`super::plane_torus_spiric`] to honour the 500-line file
//! cap. See that module's docs for the mathematics.

use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;
use popkern_math::interval::Interval;
use popkern_math::roots::root_places;
use std::f64::consts::TAU;

/// Precomputed frame and coefficients for one plane×torus pair.
pub(super) struct SpiricFrame {
    plane_origin: Point3,
    n_hat: Vec3,
    plane_u: Vec3,
    plane_v: Vec3,
    center: Point3,
    axis_n: Vec3,
    p1: Vec3,
    p2: Vec3,
    big_r: f64,
    r: f64,
    n1: f64,
    n2: f64,
    na: f64,
    d0: f64,
    /// Level shifts spelling tangent crossings within the tolerance
    /// (`crossing::tangent_crossings`); empty for an exact section.
    bumps: Vec<crossing::LevelBump>,
}

impl SpiricFrame {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new(
        plane_origin: Point3,
        n_hat: Vec3,
        plane_u: Vec3,
        plane_v: Vec3,
        center: Point3,
        axis_n: Vec3,
        big_r: f64,
        r: f64,
    ) -> Option<Self> {
        let (p1, p2) = crate::geometry::analytic_surfaces::orthonormal_basis(axis_n);
        let n1 = n_hat.dot(&p1);
        let n2 = n_hat.dot(&p2);
        let na = n_hat.dot(&axis_n);
        let d0 = (plane_origin - center).dot(&n_hat);
        if !(n1.is_finite() && n2.is_finite() && na.is_finite() && d0.is_finite()) {
            return None;
        }
        // The radial normal component must be meaningful — the
        // axis-perpendicular case is owned by the circle arm.
        if (n1 * n1 + n2 * n2).sqrt() < 1.0e-9 {
            return None;
        }
        Some(Self {
            plane_origin,
            n_hat,
            plane_u,
            plane_v,
            center,
            axis_n,
            p1,
            p2,
            big_r,
            r,
            n1,
            n2,
            na,
            d0,
            bumps: Vec::new(),
        })
    }

    /// The signed distance from the tube centre at `u` to the plane along
    /// its normal, less the level shifts there: the torus points at tube
    /// angle `v` lie on the shifted level where `K cos(v - φ) = A`.
    fn a_at(&self, u: f64) -> f64 {
        self.d0 - self.big_r * self.m_at(u) - self.shift_at(u)
    }

    fn m_at(&self, u: f64) -> f64 {
        self.n1 * u.pcos() + self.n2 * u.psin()
    }

    pub(super) fn f_at(&self, u: f64) -> f64 {
        let m = self.m_at(u);
        let a = self.a_at(u);
        let k_sq = self.r * self.r * (m * m + self.na * self.na);
        a * a - k_sq
    }

    fn f_deriv_at(&self, u: f64) -> f64 {
        let m = self.m_at(u);
        let m_prime = -self.n1 * u.psin() + self.n2 * u.pcos();
        let a = self.d0 - self.big_r * m;
        -2.0 * m_prime * (self.big_r * a + self.r * self.r * m)
    }

    /// All roots of `F` on `[0, TAU)`, in closed form. `F` is a
    /// quadratic in the radial normal component `m`,
    /// `(R² − r²)·m² − 2·d0·R·m + d0² − r²·na²`, and `m(u) = M·cos(u − ψ)`
    /// with `M = |(n1, n2)|`, `ψ = atan2(n2, n1)`: each real root `m_k`
    /// with `|m_k| ≤ M` is met at `u = ψ ± acos(m_k / M)`. A dense sign
    /// scan missed root pairs closer than its step: a plane parallel to
    /// the axis at `c` from a meridian plane is feasible on an arc of
    /// `2rc / (R² − r²)` only, under the 2048-sample step for `c` under
    /// 0.023 on a torus (5, 1.5), which then read as missing the torus,
    /// and a slab there was not subtracted at all (PK-1173).
    pub(super) fn feasibility_roots(&self) -> Vec<f64> {
        let big_m = self.n1.phypot(self.n2);
        let psi = self.n2.patan2(self.n1);
        let [major, minor, d0, na] = [self.big_r, self.r, self.d0, self.na].map(Interval::point);
        let equation = [
            d0.sqr() - (minor * na).sqr(),
            (d0 * major).scale(-2.0),
            (major - minor) * (major + minor),
        ];
        let reach = big_m * (1.0 + 1.0e-12);
        let ms = root_places(&equation, Interval::spanning(-reach, reach)).unwrap_or_default();
        let mut roots = Vec::new();
        for m in ms {
            let x = m / big_m;
            if !x.is_finite() || x.abs() > 1.0 + 1.0e-12 {
                continue;
            }
            let half = x.clamp(-1.0, 1.0).pacos();
            for u in [psi + half, psi - half] {
                roots.push(self.polish_root(crate::geometry::chart::ops::wrap_into(u, 0.0, TAU)));
            }
        }
        roots.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        roots.dedup_by(|a, b| (*a - *b).abs() < 1.0e-10);
        roots
    }

    /// `u` refined by Newton steps on `F` while each lowers `|F|` (the
    /// closed form's `acos` loses digits where `m` nears `±M`).
    fn polish_root(&self, mut u: f64) -> f64 {
        for _ in 0..4 {
            let (f, df) = (self.f_at(u), self.f_deriv_at(u));
            if f == 0.0 || df == 0.0 || !df.is_finite() {
                break;
            }
            let next = u - f / df;
            if !next.is_finite() || self.f_at(next).abs() >= f.abs() {
                break;
            }
            u = crate::geometry::chart::ops::wrap_into(next, 0.0, TAU);
        }
        u
    }

    /// Maximal `F < 0` arcs between consecutive roots (cyclic; the
    /// wrap arc runs past TAU).
    pub(super) fn active_arcs(&self, roots: &[f64]) -> Vec<(f64, f64)> {
        let mut arcs = Vec::new();
        for (i, &ua) in roots.iter().enumerate() {
            let ub = if i + 1 < roots.len() {
                roots[i + 1]
            } else {
                roots[0] + TAU
            };
            if ub - ua < 1.0e-9 {
                continue;
            }
            if self.f_at(0.5 * (ua + ub)) < 0.0 {
                arcs.push((ua, ub));
            }
        }
        arcs
    }

    /// Tube angle for branch `sign` at `u`, continuity-unwrapped
    /// against `prev`. Where the branches meet (`met`, an arc's end)
    /// `|A| = K`: taken as told, never read back, as the angle goes with
    /// the root of what `A / K` is short of one.
    fn v_branch(&self, u: f64, sign: f64, met: bool, prev: Option<f64>) -> f64 {
        let m = self.m_at(u);
        let a = self.a_at(u);
        let k = self.r * (m * m + self.na * self.na).sqrt();
        let ratio = if k > 0.0 {
            (a / k).clamp(-1.0, 1.0)
        } else {
            1.0
        };
        let ratio = if met { ratio.signum() } else { ratio };
        let phi = self.na.patan2(m);
        let mut v = phi + sign * ratio.pacos();
        if let Some(p) = prev {
            v -= TAU * ((v - p) / TAU).round();
        }
        v
    }

    fn sample_at(&self, u: f64, v: f64, swapped: bool) -> MarchSample {
        let rho = self.big_r + self.r * v.pcos();
        // On a shifted level the torus point lies `shift` off the plane:
        // the sample stands halfway, within half of it of both.
        let point = self.center
            + self.p1 * (rho * u.pcos())
            + self.p2 * (rho * u.psin())
            + self.axis_n * (self.r * v.psin())
            + self.n_hat * (0.5 * self.shift_at(u));
        let d = point - self.plane_origin;
        let ul = self.plane_u.dot(&self.plane_u);
        let vl = self.plane_v.dot(&self.plane_v);
        let pu = if ul > 1e-30 {
            d.dot(&self.plane_u) / ul
        } else {
            d.dot(&self.plane_u)
        };
        let pv = if vl > 1e-30 {
            d.dot(&self.plane_v) / vl
        } else {
            d.dot(&self.plane_v)
        };
        if swapped {
            MarchSample {
                u1: u,
                v1: v,
                u2: pu,
                v2: pv,
                point,
            }
        } else {
            MarchSample {
                u1: pu,
                v1: pv,
                u2: u,
                v2: v,
                point,
            }
        }
    }

    /// One full-period loop on tube branch `sign` (the root-free case:
    /// the plane cuts every tube circle). The chain ends exactly one
    /// axis period after it starts, closing the loop.
    pub(super) fn full_period_branch(
        &self,
        sign: f64,
        n: usize,
        swapped: bool,
    ) -> Vec<MarchSample> {
        let mut samples = Vec::with_capacity(n);
        let mut prev_v: Option<f64> = None;
        for i in 0..n {
            let u = TAU * i as f64 / (n - 1) as f64;
            let v = self.v_branch(u, sign, false, prev_v);
            prev_v = Some(v);
            samples.push(self.sample_at(u, v, swapped));
        }
        samples
    }

    /// The section over the active arc `[ua, ub]`, as sample chains, each
    /// with whether it closes: forward along the `v+` branch and back along
    /// `v−`, the branches meeting at the arc ends where `|A| = K`.
    ///
    /// The tube angle has a square-root turning point at each arc end
    /// (`v − φ ~ ±√(u − u_root)`), so uniform-in-`u` samples starve
    /// exactly the high-curvature turns and the fit plateaus around
    /// 1e-4 (measured on the 30°-oblique fixture). Cosine clustering
    /// (`u = ua + (ub−ua)·(1−cos πs)/2`) puts sample density ∝ 1/√ of
    /// the distance to each end and restores fit convergence.
    ///
    /// At a tangent crossing the branches meet at a corner, and a corner
    /// lies at a chain's end: fitted across, it was rounded off by 29
    /// tolerances, and no check against the surfaces saw it, as they lie
    /// within the tolerance of each other far to the side there (PT-V
    /// 10111191). So a loop starts at its crossing, and between two each
    /// branch is a chain of its own.
    ///
    /// The ends are the arc's own, so a loop closes to the bit: read back
    /// through `acos`, the ends of a lens 5e-7 deep in a ring a kilometre
    /// across stood 2.3e-6 apart, and the boolean dropped the open record as
    /// a graze (PT-I 473).
    pub(super) fn arc_chains(
        &self,
        (ua, ub): (f64, f64),
        n: usize,
        swapped: bool,
    ) -> Vec<(Vec<MarchSample>, bool)> {
        let run = |(from, to): (f64, f64), sign: f64, chain: &mut Vec<(f64, f64)>| {
            for i in usize::from(!chain.is_empty())..n {
                let s = i as f64 / (n - 1) as f64;
                let between = from + (to - from) * 0.5 * (1.0 - (std::f64::consts::PI * s).pcos());
                let (u, met) = match i {
                    0 => (from, true),
                    i if i == n - 1 => (to, true),
                    _ => (between, false),
                };
                let v = self.v_branch(u, sign, met, chain.last().map(|c| c.1));
                chain.push((u, v));
            }
        };
        let forward = ((ua, ub), 1.0);
        let back = ((ub, ua), -1.0);
        let runs = match (self.crosses_at(ua), self.crosses_at(ub)) {
            (true, true) => vec![vec![forward], vec![back]],
            (false, true) => vec![vec![back, forward]],
            (_, false) => vec![vec![forward, back]],
        };
        // Between two crossings a branch closes only round the whole axis.
        let round = self.crossings() == 1;
        runs.into_iter()
            .map(|runs| {
                let mut chain = Vec::with_capacity(runs.len() * n);
                for &(over, sign) in &runs {
                    run(over, sign, &mut chain);
                }
                let samples = chain
                    .iter()
                    .map(|&(u, v)| self.sample_at(u, v, swapped))
                    .collect();
                (samples, runs.len() == 2 || round)
            })
            .collect()
    }

    /// Verify a fitted intersection curve SERVES: the 3D curve lies on
    /// both surfaces within `gate`, and BOTH pcurves are
    /// co-parameterized with it (`S(uv(t)) ≈ curve(t)`). The pcurve
    /// checks matter as much as the 3D ones — downstream UV clipping
    /// evaluates trim endpoints through the pcurves, and an unverified
    /// pcurve fit left a boolean split endpoint 1.8e-5 off the rim
    /// circle (measured: rim-fillet strip × cuboid wall; the split
    /// stage's edge insertion rejected it as PointOffCurve). 257
    /// check parameters are coprime with every sample ladder size so
    /// fit error cannot alias into the checks.
    pub(super) fn fitted_curve_serves(
        &self,
        curve: &crate::geometry::curve_on_surface::CurveOnSurface,
        swapped: bool,
        gate: f64,
    ) -> bool {
        let checks = 257;
        for i in 0..=checks {
            let t = i as f64 / checks as f64;
            let p = curve.curve_3d.point_at(t);
            let plane_err = (p - self.plane_origin).dot(&self.n_hat).abs();
            let d = p - self.center;
            let h = d.dot(&self.axis_n);
            let rho = (d - self.axis_n * h).length();
            let torus_err =
                (((rho - self.big_r) * (rho - self.big_r) + h * h).sqrt() - self.r).abs();
            if plane_err > gate || torus_err > gate {
                return false;
            }
            let (uv_torus, uv_plane) = if swapped {
                (curve.curve_uv1.point_at(t), curve.curve_uv2.point_at(t))
            } else {
                (curve.curve_uv2.point_at(t), curve.curve_uv1.point_at(t))
            };
            let rho_t = self.big_r + self.r * uv_torus.y.pcos();
            let torus_point = self.center
                + self.p1 * (rho_t * uv_torus.x.pcos())
                + self.p2 * (rho_t * uv_torus.x.psin())
                + self.axis_n * (self.r * uv_torus.y.psin());
            let plane_point =
                self.plane_origin + self.plane_u * uv_plane.x + self.plane_v * uv_plane.y;
            if torus_point.distance_to(&p) > gate || plane_point.distance_to(&p) > gate {
                return false;
            }
        }
        true
    }
}

#[path = "plane_torus_spiric_crossing.rs"]
mod crossing;
