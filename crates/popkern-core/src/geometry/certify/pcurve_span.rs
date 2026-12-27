//! One span of a NURBS curve in the plane, prepared for many readings.
//!
//! A proof along a curve reads each of its spans over and over, a shorter
//! piece at a time. Writing the span in Bernstein form costs more than a
//! reading, so it is done once.

use super::super::bernstein::{self, Coef};
use super::{CertifyDecline, IntervalVec2, PCURVE_JET_TERMS, PcurveJet, pt};
use popkern_math::interval::Interval;
use std::ops::Div;

/// A span's homogeneous partials `dᵏ(wu, wv, w)/dtᵏ`, each in Bernstein form
/// over the span.
#[derive(Debug, Clone)]
pub struct CurveSpan {
    knots: (f64, f64),
    nets: Vec<Vec<Coef<3>>>,
    /// Whether every weight is exactly one: the curve is its own numerator.
    unweighted: bool,
}

impl CurveSpan {
    /// Span `span` of the curve with these homogeneous control points.
    pub(super) fn new(
        degree: usize,
        knots: &[f64],
        homogeneous: &[Coef<3>],
        span: usize,
    ) -> CurveSpan {
        let ctrl = &homogeneous[span - degree..=span];
        let width = pt(knots[span + 1]) - pt(knots[span]);
        let mut net = bernstein::bspline_span_to_bernstein(degree, knots, span, ctrl);
        let mut nets = Vec::with_capacity(PCURVE_JET_TERMS);
        while nets.len() < PCURVE_JET_TERMS && !net.is_empty() {
            let next = bernstein::derivative_net(&net, width);
            nets.push(std::mem::replace(&mut net, next));
        }
        CurveSpan {
            knots: (knots[span], knots[span + 1]),
            nets,
            unweighted: ctrl.iter().all(|c| c[2] == pt(1.0)),
        }
    }

    /// The span's jet over `t`, extended beyond the span where `t` leaves it.
    pub fn jet(&self, t: Interval) -> Result<PcurveJet, CertifyDecline> {
        let local = |x: f64| bernstein::local_param(x, self.knots.0, self.knots.1);
        let (lo, hi) = (local(t.lo()), local(t.hi()));
        let mut h = [[pt(0.0); 3]; PCURVE_JET_TERMS];
        for (slot, net) in h.iter_mut().zip(&self.nets) {
            *slot = bernstein::hull(&bernstein::restrict(net, lo, hi));
        }
        let d = if self.unweighted {
            h.map(|[u, v, _]| IntervalVec2::new(u, v))
        } else {
            quotient(&h)?
        };
        let jet = PcurveJet { d };
        if jet.is_finite() {
            Ok(jet)
        } else {
            Err(CertifyDecline::NonFinite)
        }
    }
}

/// Leibniz: `C⁽ᵏ⁾ = (A⁽ᵏ⁾ − Σ_{j≥1} C(k,j) w⁽ʲ⁾ C⁽ᵏ⁻ʲ⁾) / w`.
fn quotient(
    h: &[Coef<3>; PCURVE_JET_TERMS],
) -> Result<[IntervalVec2; PCURVE_JET_TERMS], CertifyDecline> {
    let w = h[0][2];
    if w.contains_zero() {
        return Err(CertifyDecline::DenominatorContainsZero);
    }
    let binom = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, m| acc * (n - m) as f64 / (m + 1) as f64)
    };
    let mut c = [[pt(0.0); 2]; PCURVE_JET_TERMS];
    for k in 0..PCURVE_JET_TERMS {
        for axis in 0..2 {
            let mut acc = h[k][axis];
            for j in 1..=k {
                acc = acc - (h[j][2] * c[k - j][axis]).scale(binom(k, j));
            }
            c[k][axis] = acc.div(w);
        }
    }
    Ok(c.map(|[u, v]| IntervalVec2::new(u, v)))
}
