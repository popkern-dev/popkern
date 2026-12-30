//! Damped Newton on the gap's gradient (split from `contact_discovery.rs`
//! for the file-size limit).

use super::ParamWindow;
use super::{Gap, NEWTON_STEPS, evaluated_normal};
use crate::geometry::Point3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_math::PortableMath;

/// A warm foot within this fraction of the resolution of converged is
/// kept (see `Walk::warm`).
const WARM_FOOT_SLACK: f64 = 1e-3;

/// Damped Newton on `∇g = 0` from `seed`, derivatives by central
/// differences of step `h` (parameter units), kept inside `w`; the point
/// reached is polished with the gradient's fourth-order stencil.
pub(super) fn newton_critical(
    (s1, periods): (&dyn SurfaceEval, Periods),
    gap: &Gap<'_>,
    seed: (f64, f64),
    h: f64,
    w: ParamWindow,
) -> Option<((f64, f64), f64)> {
    // Each parameter's difference step in proportion to its window: one
    // step for an angle and a length (a cylinder at scale 1000: 0.2 in
    // both) differenced the angle over a fifth of a radian, and Newton
    // stalled 0.1 from the touch with its gap six tolerances.
    let (wu, wv) = ((w.0.1 - w.0.0).abs(), (w.1.1 - w.1.0).abs());
    let wide = wu.max(wv);
    let (hu, hv) = if wide > 0.0 && wide.is_finite() {
        (h * (wu / wide).max(1e-3), h * (wv / wide).max(1e-3))
    } else {
        (h, h)
    };
    let walk = Walk {
        s1,
        periods,
        gap,
        w,
    };
    let mut uv = walk.run(seed, hu, hv, NEWTON_STEPS, false)?;
    // A central difference's error grows with its step squared: the
    // window's step (a sixth of a length unit at scale 1000) left the
    // point 4e-5 from a cone's touch on a cylinder, where the normals
    // already part by more than the tolerance allows. The gradient's
    // fourth-order stencil at the same step removes it; a shorter step
    // would instead raise the rounding noise, and on a flat touch (the
    // gap quartic) Newton stops where the gradient sinks under it.
    if let Some(polished) = walk.run(uv, hu, hv, NEWTON_STEPS / 4, true) {
        uv = polished;
    }
    Some((uv, walk.g(uv.0, uv.1)?))
}

/// Whether a foot `c` on the edge of `s2`'s domain, residual `r`, is
/// the nearest point there: square to each free direction within `1e-9`
/// of `bound`, the residual pointing out of the domain across each
/// constrained one, and a free direction of length (a closed chart's seam
/// is not an edge: the surface goes on across it; nor is a pole's collapsed
/// row: a foot crawling to it stops short). A ball read
/// against a fillet strip found every foot on the strip's edge, the
/// interior test refused them all (their residual all tangential) and
/// 95% of a march's gap readings fell back to the cold projection, which
/// answered the same feet.
fn edge_foot_stationary(
    s2: &SurfaceGeometry,
    c: (f64, f64),
    r: crate::geometry::Vec3,
    bound: f64,
) -> bool {
    let ((u0, u1), (v0, v1)) = s2.parameter_range();
    let at = |x: f64, lo: f64, hi: f64| {
        let eps = 1e-12 * (hi - lo).abs().max(1e-300);
        if (x - lo).abs() <= eps {
            -1.0
        } else if (x - hi).abs() <= eps {
            1.0
        } else {
            0.0
        }
    };
    let closed = crate::geometry::chart::ChartDescriptor::closed_of(s2);
    let side = |x: f64, (lo, hi): (f64, f64), closed: bool| {
        if closed { 0.0 } else { at(x, lo, hi) }
    };
    let (side_u, side_v) = (side(c.0, (u0, u1), closed.0), side(c.1, (v0, v1), closed.1));
    if side_u == 0.0 && side_v == 0.0 {
        return false;
    }
    let (su, sv) = (s2.partial_u(c.0, c.1), s2.partial_v(c.0, c.1));
    let gate = |d: crate::geometry::Vec3| 1e-9 * bound * d.length() + 1e-300;
    let mut free = false;
    for (side, d) in [(side_u, su), (side_v, sv)] {
        if side == 0.0 {
            if r.dot(&d).abs() > gate(d) || d.length() <= 1e-12 * su.length().max(sv.length()) {
                return false;
            }
            free = true;
        } else if side * r.dot(&d) < -gate(d) {
            return false;
        }
    }
    // A corner holds no free direction: its own outward cone decides.
    free || (side_u != 0.0 && side_v != 0.0)
}

/// The periods of a chart's u and v a window spans whole.
type Periods = (Option<f64>, Option<f64>);

/// One Newton walk's surroundings.
struct Walk<'a> {
    s1: &'a dyn SurfaceEval,
    /// The periods of `s1` the window spans whole.
    periods: Periods,
    gap: &'a Gap<'a>,
    w: ParamWindow,
}

/// A gap read by the full projection: where on `s1`, how far from
/// `s2`, and the foot there.
struct Anchor {
    p: Point3,
    dist: f64,
    foot: (f64, f64),
    /// The gap's gradient there in closed form, where the foot lies
    /// inside `s2`'s domain (`Walk::slope`).
    slope: Option<(f64, f64)>,
}

impl Walk<'_> {
    fn g(&self, u: f64, v: f64) -> Option<f64> {
        self.gap.at(self.s1, (u, v)).map(|(x, _)| x)
    }

    /// The gap at `(u, v)` by the full projection, kept as the anchor
    /// of the readings beside it.
    fn anchor(&self, u: f64, v: f64) -> Option<(f64, Anchor)> {
        let p = self.s1.point_at(u, v);
        let (g, foot) = self.gap.at(self.s1, (u, v))?;
        Some((g, self.anchored(u, v, p, foot)))
    }

    /// The anchor of the point `p` at `(u, v)` with its foot.
    fn anchored(&self, u: f64, v: f64, p: Point3, foot: (f64, f64)) -> Anchor {
        let dist = p.distance_to(&self.gap.s2.point_at(foot.0, foot.1));
        let slope = self.slope(u, v, foot);
        Anchor {
            p,
            dist,
            foot,
            slope,
        }
    }

    /// The gap's gradient at `(u, v)` with its foot on `s2`, in closed
    /// form: the foot is the nearest point, so `p − q` stands along the
    /// unit normal `n` there, the foot's own motion is tangent and `n`'s
    /// change is square to `n`, and `∇g = (n · S₁ᵤ, n · S₁ᵥ)`. Each
    /// central difference of `g` cost two projections and a Newton step
    /// asked for twenty (PK-1284: a cylinder's walks against a G2 block's
    /// corner pieces, 2.9 million projections in one corpus scene). A foot
    /// on the edge of `s2`'s domain is a constrained minimum, where `p − q`
    /// need not stand along the normal: `None`, and the differences
    /// answer.
    fn slope(&self, u: f64, v: f64, foot: (f64, f64)) -> Option<(f64, f64)> {
        let s2 = self.gap.s2;
        let ((u0, u1), (v0, v1)) = s2.parameter_range();
        let (pu, pv) = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(s2);
        let inside = |x: f64, lo: f64, hi: f64, period: Option<f64>| {
            period.is_some() || {
                let eps = 1e-12 * (hi - lo).abs().min(1e300);
                (!lo.is_finite() || x > lo + eps) && (!hi.is_finite() || x < hi - eps)
            }
        };
        if !(inside(foot.0, u0, u1, pu) && inside(foot.1, v0, v1, pv)) {
            return None;
        }
        let n = evaluated_normal(s2, foot)?;
        let (su, sv) = self.s1.first_partials(u, v);
        Some((n.dot(&su), n.dot(&sv)))
    }

    /// The closed-form gradient at `(u, v)`, its foot refined from `a`'s
    /// (or projected afresh); `None` on a domain edge.
    fn slope_from(&self, u: f64, v: f64, a: &Anchor) -> Option<(f64, f64)> {
        let p = self.s1.point_at(u, v);
        let foot = match self.warm(&p, a) {
            Some((_, foot)) => foot,
            None => self.gap.at(self.s1, (u, v))?.1,
        };
        self.slope(u, v, foot)
    }

    /// The gap's second derivatives at `(u, v)` by central differences
    /// of the closed-form gradient (four projections, where the gap's own
    /// differences took nine), when it is defined at each point.
    fn curvature_from_slopes(
        &self,
        (u, v): (f64, f64),
        (hu, hv): (f64, f64),
        a: &Anchor,
    ) -> Option<(f64, f64, f64)> {
        a.slope?;
        let (e, w) = (
            self.slope_from(u + hu, v, a)?,
            self.slope_from(u - hu, v, a)?,
        );
        let (n, s) = (
            self.slope_from(u, v + hv, a)?,
            self.slope_from(u, v - hv, a)?,
        );
        let huu = (e.0 - w.0) / (2.0 * hu);
        let hvv = (n.1 - s.1) / (2.0 * hv);
        let huv = 0.5 * ((e.1 - w.1) / (2.0 * hu) + (n.0 - s.0) / (2.0 * hv));
        Some((huu, huv, hvv))
    }

    /// The anchor at `(u, v)`, a Newton step's trial point beside
    /// `prev`: its foot refined from `prev`'s under the same bound as a
    /// stencil reading (`warm`), else by the full projection. Each trial
    /// read cold held a cylinder's walks against a G2 block's corner
    /// pieces a fifth of a corpus scene (PK-1284).
    fn anchor_from(&self, u: f64, v: f64, prev: &Anchor) -> Option<(f64, Anchor)> {
        let p = self.s1.point_at(u, v);
        let Some((g, foot)) = self.warm(&p, prev) else {
            return self.anchor(u, v);
        };
        Some((g, self.anchored(u, v, p, foot)))
    }

    /// The gap at `(u, v)`, a stencil point beside `a`'s, refined from
    /// `a`'s foot where `warm` keeps it, else by the full projection.
    fn g_from(&self, u: f64, v: f64, a: &Anchor) -> Option<f64> {
        let p = self.s1.point_at(u, v);
        match self.warm(&p, a) {
            Some((x, _)) => Some(x),
            None => self.g(u, v),
        }
    }

    /// The gap of `p` and its foot, the foot refined from `a`'s alone on
    /// a NURBS or Gregory surface (PK-1301: every reading a cold
    /// multi-start projection held a slow scene's walk 700 s; PK-1284: a
    /// G2 block's corner pieces, read cold, held a cylinder's walks
    /// against them most of 375 s). The nearest point lies within `a`'s
    /// distance plus the step between `p` and `a`'s point; a foot past
    /// that bound is another sheet's local minimum, and `None` leaves the
    /// reading to the full projection, as on analytic surfaces, which
    /// project in closed form and need no seed.
    fn warm(&self, p: &Point3, a: &Anchor) -> Option<(f64, (f64, f64))> {
        let (s2, p) = (self.gap.s2, *p);
        let near = match s2 {
            SurfaceGeometry::Nurbs(n) => n.closest_point_near(&p, a.foot),
            // Not periodic: each axis clamps to the patch's square.
            SurfaceGeometry::Gregory(_) => crate::geometry::surface::closest_point_from_seeds(
                s2,
                &p,
                &[a.foot],
                (false, false),
                1,
            ),
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::PolyhedralSpline(_) => None,
        }?;
        let bound = a.dist + p.distance_to(&a.p);
        // A foot is kept where Gauss-Newton converged: the residual
        // stands square to the surface (at a revolved chart's pole it
        // crawls along the one usable direction and stops short; a cup's
        // tip on a ball was located 1.4e-4 off) and lies within the bound.
        // A foot on the domain's edge is a constrained minimum: square to
        // the edge, the residual leaving across it (`edge_foot_stationary`).
        let r = p - s2.point_at(near.0, near.1);
        let n = s2.normal_at(near.0, near.1).normalized()?;
        let tangential = (r - n * r.dot(&n)).length();
        // Both tests allow a thousandth of the resolution: at a contact
        // the bound falls to the stencil's step, a billionth of which is
        // under the last bit of a point a metre out, no foot passed and
        // every reading fell to the cold projection (0.1 s a contact
        // search, a pyramid's apex scan hours). A foot that far off along
        // the surface misreads the gap only to second order.
        let slack = WARM_FOOT_SLACK * crate::resolution::LINEAR;
        let converged = r.length() <= bound * (1.0 + 1e-9) + slack
            && (tangential <= 1e-9 * bound + slack || edge_foot_stationary(s2, near, r, bound));
        if !converged {
            return None;
        }
        self.gap.reading(&p, near)
    }

    /// The gradient at `(u, v)` by central differences of steps `hu`,
    /// `hv`, of the fourth order when `fine`, each reading refined from
    /// the anchor at `(u, v)`.
    fn gradient(
        &self,
        (u, v): (f64, f64),
        (hu, hv): (f64, f64),
        fine: bool,
        a: &Anchor,
    ) -> Option<(f64, f64)> {
        if a.slope.is_some() {
            return a.slope;
        }
        let g = |u: f64, v: f64| self.g_from(u, v, a);
        let d = |f: &dyn Fn(f64) -> Option<f64>, h: f64| -> Option<f64> {
            let (p, m) = (f(h)?, f(-h)?);
            if !fine {
                return Some((p - m) / (2.0 * h));
            }
            let (p2, m2) = (f(2.0 * h)?, f(-2.0 * h)?);
            Some((8.0 * (p - m) - (p2 - m2)) / (12.0 * h))
        };
        Some((d(&|t| g(u + t, v), hu)?, d(&|t| g(u, v + t), hv)?))
    }

    /// Levenberg–Marquardt from `start` with steps `hu`, `hv`, the
    /// gradient of the fourth order when `fine`.
    fn run(
        &self,
        start: (f64, f64),
        hu: f64,
        hv: f64,
        steps: usize,
        fine: bool,
    ) -> Option<(f64, f64)> {
        let (s1, w) = (self.s1, self.w);
        // A step leaving the window wraps across a whole period, else
        // stops at the edge (a contact at a pole lies on it).
        let settle = |x: f64, (lo, hi): (f64, f64), period: Option<f64>| {
            let (lo, hi) = (lo.min(hi), lo.max(hi));
            match period {
                Some(p) => lo + crate::geometry::chart::ops::wrap_into(x - lo, 0.0, p),
                None => x.clamp(lo, hi),
            }
        };
        let (mut u, mut v) = start;
        let mut mu = 1e-6;
        let mut here = self.anchor(u, v)?;
        for _ in 0..steps {
            let (c, a) = (here.0, &here.1);
            let (gu, gv) = self.gradient((u, v), (hu, hv), fine, a)?;
            // The second derivatives from the closed-form gradient where
            // it holds, else from the gap's own nine-point stencil.
            let (huu, huv, hvv) = match self.curvature_from_slopes((u, v), (hu, hv), a) {
                Some(h) => h,
                None => {
                    let g = |u: f64, v: f64| self.g_from(u, v, a);
                    let (e, wv) = (g(u + hu, v)?, g(u - hu, v)?);
                    let (n, s) = (g(u, v + hv)?, g(u, v - hv)?);
                    let (ne, nw) = (g(u + hu, v + hv)?, g(u - hu, v + hv)?);
                    let (se, sw) = (g(u + hu, v - hv)?, g(u - hu, v - hv)?);
                    (
                        (e - 2.0 * c + wv) / (hu * hu),
                        (ne - nw - se + sw) / (4.0 * hu * hv),
                        (n - 2.0 * c + s) / (hv * hv),
                    )
                }
            };
            // The chart's speeds: lengths on the surface per unit of
            // each parameter.
            let speed = |a: Point3, b: Point3, step: f64| a.distance_to(&b) / (2.0 * step);
            let su = speed(s1.point_at(u + hu, v), s1.point_at(u - hu, v), hu);
            let sv = speed(s1.point_at(u, v + hv), s1.point_at(u, v - hv), hv);
            let floor = 1e-3 * su.max(sv).max(f64::MIN_POSITIVE);
            let (su, sv) = (su.max(floor), sv.max(floor));
            // Levenberg–Marquardt on the gradient: (H + μ|H|) Δ = −∇g,
            // the damping per unit length too. Taken in parameter units
            // (|H| the larger of an angle's curvature per radian² and a
            // length's per length², at scale 0.001 a millionfold apart),
            // a millionth of it cancelled a saddle's curvature along the
            // angle: Newton stepped three times past a tangent crossing,
            // and then the wrong way.
            let scale = (huu.abs() / (su * su))
                .max(hvv.abs() / (sv * sv))
                .max(1e-300);
            let (a, b, d) = (huu + mu * scale * su * su, huv, hvv + mu * scale * sv * sv);
            let det = a * d - b * b;
            if det.abs() <= 1e-300 {
                mu *= 10.0;
                continue;
            }
            let du = -(d * gu - b * gv) / det;
            let dv = -(-b * gu + a * gv) / det;
            let (nu, nv) = (
                settle(u + du, w.0, self.periods.0),
                settle(v + dv, w.1, self.periods.1),
            );
            // Accept a step that does not grow the gradient, measured
            // per unit length on the surface: in parameter units an
            // angle's component at radius 1000 outweighed a length's a
            // thousandfold, and every Newton step along a shallow valley
            // read as worse (the damping then crawled, stalling with the
            // gap 2.5).
            let grad_now = (gu / su).phypot(gv / sv);
            let there = self.anchor_from(nu, nv, &here.1)?;
            let next = self.gradient((nu, nv), (hu, hv), fine, &there.1)?;
            let grad_next = (next.0 / su).phypot(next.1 / sv);
            if grad_next <= grad_now {
                (u, v) = (nu, nv);
                here = there;
                mu = (mu * 0.3).max(1e-12);
                if du.abs() <= 1e-6 * hu.max(1e-12) && dv.abs() <= 1e-6 * hv.max(1e-12) {
                    break;
                }
            } else {
                mu *= 10.0;
                if mu > 1e8 {
                    break;
                }
            }
        }
        Some((u, v))
    }
}

#[cfg(test)]
#[path = "contact_discovery_newton_tests.rs"]
mod tests;
