//! Rigorous jet enclosures of rational tensor-product B-spline
//! surfaces over parameter boxes.
//!
//! Per knot span the homogeneous surface is converted to a Bernstein
//! net (interval blossoms), differentiated as Bernstein nets, and
//! restricted to the query box by interval de Casteljau; the hulls
//! enclose every homogeneous partial over the box. Euclidean partials
//! follow by the Leibniz quotient rule in interval arithmetic.

use super::CertifyDecline;
use super::bernstein::{self, Coef};
use super::interval_vec::IntervalVec3;
use super::surface_jet::{JET_ORDERS, MAX_JET_ORDER, SurfaceJet, jet_slot, jet_slots};
use crate::geometry::nurbs_surface::NurbsSurface;
use popkern_math::hash::FastHashMap as HashMap;
use popkern_math::interval::Interval;
use std::ops::Div;

type Net = Vec<Vec<Coef<4>>>;

#[path = "nurbs_position_hull.rs"]
mod position_hull;
#[path = "span_box.rs"]
mod span_box;
#[path = "span_taylor.rs"]
mod span_taylor;

/// Most knot-span pieces one straddling box may be cut into.
const MAX_KNOT_PIECES: usize = 64;

/// Bernstein nets of the homogeneous partials on one knot span, up to the
/// highest order asked of it so far.
#[derive(Debug, Clone)]
struct SpanNets {
    u: (f64, f64),
    v: (f64, f64),
    /// Indexed like [`JET_ORDERS`]; a prefix of whole orders.
    nets: Vec<Net>,
    /// The highest order's range over the whole span, once asked for.
    last: Option<span_taylor::LastOrder>,
}

impl SpanNets {
    /// Fill the first `slots` partials, each from the one of an order less.
    fn differentiate_to(&mut self, slots: usize) {
        let width = |(a, b): (f64, f64)| Interval::point(b) - Interval::point(a);
        for &(a, b) in &JET_ORDERS[self.nets.len().min(slots)..slots] {
            let net = if b > 0 {
                self.nets[jet_slot(a, b - 1)]
                    .iter()
                    .map(|row| bernstein::derivative_net(row, width(self.v)))
                    .collect()
            } else {
                let columns = transpose(&self.nets[jet_slot(a - 1, 0)]);
                let columns: Net = columns
                    .iter()
                    .map(|column| bernstein::derivative_net(column, width(self.u)))
                    .collect();
                transpose(&columns)
            };
            self.nets.push(net);
        }
    }
}

/// A NURBS surface prepared for jet enclosure. Span nets are built on
/// first use and cached.
#[derive(Debug, Clone)]
pub struct NurbsJetSource {
    degree: (usize, usize),
    knots_u: Vec<f64>,
    knots_v: Vec<f64>,
    num: (usize, usize),
    /// Homogeneous control points `(w·x, w·y, w·z, w)`, index
    /// `i_u · num_v + i_v`.
    homogeneous: Vec<Coef<4>>,
    cache: HashMap<(usize, usize), SpanNets>,
    /// Box enclosure buffers and iso-line caches (see [`span_box`]).
    boxes: span_box::SpanBoxEncloser,
}

impl NurbsJetSource {
    /// Prepare `surface`. Weights must be positive, except entries
    /// listed in `zero_weight` (ε-regularized Gregory corners whose
    /// exact rational form has weight and numerator zero), which are
    /// set to an exact zero coefficient.
    pub fn new(surface: &NurbsSurface, zero_weight: &[usize]) -> Result<Self, CertifyDecline> {
        let expected = surface.num_u * surface.num_v;
        if surface.control_points.len() != expected
            || surface.weights.len() != expected
            || surface.knots_u.len() != surface.num_u + surface.degree_u + 1
            || surface.knots_v.len() != surface.num_v + surface.degree_v + 1
        {
            return Err(CertifyDecline::MalformedNurbs);
        }
        let mut homogeneous = Vec::with_capacity(expected);
        for (k, (p, &w)) in surface
            .control_points
            .iter()
            .zip(surface.weights.iter())
            .enumerate()
        {
            if zero_weight.contains(&k) {
                homogeneous.push([Interval::point(0.0); 4]);
                continue;
            }
            if w <= 0.0 || !w.is_finite() {
                return Err(CertifyDecline::NonPositiveWeight);
            }
            let w_iv = Interval::point(w);
            homogeneous.push([
                Interval::point(p.x) * w_iv,
                Interval::point(p.y) * w_iv,
                Interval::point(p.z) * w_iv,
                w_iv,
            ]);
        }
        Ok(Self {
            degree: (surface.degree_u, surface.degree_v),
            knots_u: surface.knots_u.clone(),
            knots_v: surface.knots_v.clone(),
            num: (surface.num_u, surface.num_v),
            homogeneous,
            cache: HashMap::default(),
            boxes: span_box::SpanBoxEncloser::default(),
        })
    }

    /// The parameter domain `((u0, u1), (v0, v1))`.
    pub fn domain(&self) -> ((f64, f64), (f64, f64)) {
        let (p, q) = self.degree;
        (
            (self.knots_u[p], self.knots_u[self.num.0]),
            (self.knots_v[q], self.knots_v[self.num.1]),
        )
    }

    /// Distinct interior knot values in u and v: seam intervals are
    /// split wherever a pcurve's image crosses one.
    pub fn breaks(&self) -> (Vec<f64>, Vec<f64>) {
        (
            interior_breaks(&self.knots_u, self.degree.0, self.num.0),
            interior_breaks(&self.knots_v, self.degree.1, self.num.1),
        )
    }

    /// Enclosure of every partial up to order 6 over a box that may
    /// straddle knots: the box is cut at every interior knot it
    /// contains and the per-span enclosures are hulled. Returns
    /// whether a cut happened — across a knot the partials above the
    /// continuity order are two-valued, so a consumer must not apply
    /// a mean-value form over a straddled box.
    pub fn jet_piecewise(
        &mut self,
        u: Interval,
        v: Interval,
    ) -> Result<(SurfaceJet, bool), CertifyDecline> {
        self.jet_piecewise_to(u, v, MAX_JET_ORDER)
    }

    /// [`NurbsJetSource::jet_piecewise`] to total order `order` only:
    /// only those partial nets are restricted and divided.
    pub fn jet_piecewise_to(
        &mut self,
        u: Interval,
        v: Interval,
        order: usize,
    ) -> Result<(SurfaceJet, bool), CertifyDecline> {
        let (bu, bv) = self.breaks();
        let pieces = |x: Interval, breaks: &[f64]| -> Vec<Interval> {
            let mut cuts: Vec<f64> = vec![x.lo()];
            cuts.extend(breaks.iter().copied().filter(|&k| k > x.lo() && k < x.hi()));
            cuts.push(x.hi());
            cuts.windows(2)
                .map(|w| Interval::spanning(w[0], w[1]))
                .collect()
        };
        let (pu, pv) = (pieces(u, &bu), pieces(v, &bv));
        if pu.len() * pv.len() > MAX_KNOT_PIECES {
            return Err(CertifyDecline::SpanStraddle);
        }
        let mut out: Option<SurfaceJet> = None;
        for &x in &pu {
            for &y in &pv {
                let jet = self.jet_to(x, y, order)?;
                out = Some(match out {
                    Some(acc) => acc.hull(&jet),
                    None => jet,
                });
            }
        }
        let straddled = pu.len() * pv.len() > 1;
        out.map(|jet| (jet, straddled))
            .ok_or(CertifyDecline::MalformedNurbs)
    }

    /// Enclosure of every partial up to order 6 over the box.
    pub fn jet(&mut self, u: Interval, v: Interval) -> Result<SurfaceJet, CertifyDecline> {
        self.jet_to(u, v, MAX_JET_ORDER)
    }

    /// Enclosure of every partial up to total order `order` over the
    /// box.
    pub fn jet_to(
        &mut self,
        u: Interval,
        v: Interval,
        order: usize,
    ) -> Result<SurfaceJet, CertifyDecline> {
        let su = span_of(&self.knots_u, self.degree.0, self.num.0, u)?;
        let sv = span_of(&self.knots_v, self.degree.1, self.num.1, v)?;
        self.jet_in_span_to(u, v, (su, sv), order)
    }

    /// Knot spans `(u, v)` whose closed parameter intervals meet the
    /// box (the first/last span also covers extrapolation beyond the
    /// domain).
    pub fn spans_touching(
        &self,
        u: Interval,
        v: Interval,
    ) -> Result<Vec<(usize, usize)>, CertifyDecline> {
        if !u.is_finite() || !v.is_finite() {
            return Err(CertifyDecline::NonFinite);
        }
        let touching = |knots: &[f64], degree: usize, num: usize, x: Interval| -> Vec<usize> {
            let spans: Vec<usize> = (degree..num).filter(|&k| knots[k] < knots[k + 1]).collect();
            let (first, last) = (spans.first().copied(), spans.last().copied());
            spans
                .iter()
                .copied()
                .filter(|&k| {
                    let lo_ok = x.hi() >= knots[k] || Some(k) == first;
                    let hi_ok = x.lo() <= knots[k + 1] || Some(k) == last;
                    lo_ok && hi_ok
                })
                .collect()
        };
        let su = touching(&self.knots_u, self.degree.0, self.num.0, u);
        let sv = touching(&self.knots_v, self.degree.1, self.num.1, v);
        Ok(su
            .iter()
            .flat_map(|&a| sv.iter().map(move |&b| (a, b)))
            .collect())
    }

    /// Enclosure over the box of the polynomial of span `(su, sv)`,
    /// extended beyond that span where the box leaves it: a smooth
    /// function that equals the surface wherever the span applies.
    pub fn jet_in_span(
        &mut self,
        u: Interval,
        v: Interval,
        span: (usize, usize),
    ) -> Result<SurfaceJet, CertifyDecline> {
        self.jet_in_span_to(u, v, span, MAX_JET_ORDER)
    }

    /// [`NurbsJetSource::jet_in_span_to`] for a box small beside its span,
    /// read from its middle; `None` where the box leaves the span.
    pub fn jet_near(
        &mut self,
        u: Interval,
        v: Interval,
        (su, sv): (usize, usize),
        order: usize,
    ) -> Result<Option<SurfaceJet>, CertifyDecline> {
        let span = self.span(su, sv)?;
        let local = |x: Interval, (a, b): (f64, f64)| {
            bernstein::local_param(x.lo(), a, b).hull(bernstein::local_param(x.hi(), a, b))
        };
        let near = span.near(local(u, span.u), local(v, span.v), order);
        near.map(|homogeneous| rational_quotient(&homogeneous))
            .transpose()
    }

    fn span(&mut self, su: usize, sv: usize) -> Result<&mut SpanNets, CertifyDecline> {
        if !self.cache.contains_key(&(su, sv)) {
            let nets = self.span_nets(su, sv);
            self.cache.insert((su, sv), nets);
        }
        self.cache
            .get_mut(&(su, sv))
            .ok_or(CertifyDecline::MalformedNurbs)
    }

    /// [`NurbsJetSource::jet_in_span`] to total order `order` only.
    pub fn jet_in_span_to(
        &mut self,
        u: Interval,
        v: Interval,
        (su, sv): (usize, usize),
        order: usize,
    ) -> Result<SurfaceJet, CertifyDecline> {
        let slots = jet_slots(order.min(MAX_JET_ORDER));
        self.span(su, sv)?.differentiate_to(slots);
        let span = self
            .cache
            .get(&(su, sv))
            .ok_or(CertifyDecline::MalformedNurbs)?;
        let (au, bu) = (
            bernstein::local_param(u.lo(), span.u.0, span.u.1),
            bernstein::local_param(u.hi(), span.u.0, span.u.1),
        );
        let (av, bv) = (
            bernstein::local_param(v.lo(), span.v.0, span.v.1),
            bernstein::local_param(v.hi(), span.v.0, span.v.1),
        );
        let homogeneous = self
            .boxes
            .enclose((su, sv), &span.nets[..slots], (au, bu), (av, bv));
        rational_quotient(&homogeneous)
    }

    fn span_nets(&self, su: usize, sv: usize) -> SpanNets {
        let (p, q) = self.degree;
        let num_v = self.num.1;
        // v-direction first: each u-row of the window → Bernstein in v.
        let rows: Net = (su - p..=su)
            .map(|i| {
                let ctrl: Vec<Coef<4>> = (sv - q..=sv)
                    .map(|j| self.homogeneous[i * num_v + j])
                    .collect();
                bernstein::bspline_span_to_bernstein(q, &self.knots_v, sv, &ctrl)
            })
            .collect();
        let columns = transpose(&rows);
        let base: Net = transpose(
            &columns
                .iter()
                .map(|col| bernstein::bspline_span_to_bernstein(p, &self.knots_u, su, col))
                .collect::<Vec<_>>(),
        );
        let u = (self.knots_u[su], self.knots_u[su + 1]);
        let v = (self.knots_v[sv], self.knots_v[sv + 1]);
        let nets = vec![base];
        SpanNets {
            u,
            v,
            nets,
            last: None,
        }
    }
}

/// `net[i][j]` → `out[j][i]`.
fn transpose(net: &[Vec<Coef<4>>]) -> Net {
    let cols = net.first().map_or(0, Vec::len);
    (0..cols)
        .map(|j| net.iter().map(|row| row[j]).collect())
        .collect()
}

fn interior_breaks(knots: &[f64], degree: usize, num: usize) -> Vec<f64> {
    let (lo, hi) = (knots[degree], knots[num]);
    let mut out: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .collect();
    out.dedup();
    out
}

/// The non-empty knot span containing `[x.lo, x.hi]`. Boxes beyond
/// the domain extend the first or last span's polynomial (as the
/// kernel's evaluator does); a box straddling an interior knot is
/// declined, since the caller splits there.
fn span_of(knots: &[f64], degree: usize, num: usize, x: Interval) -> Result<usize, CertifyDecline> {
    if !x.is_finite() {
        return Err(CertifyDecline::NonFinite);
    }
    let spans: Vec<usize> = (degree..num).filter(|&k| knots[k] < knots[k + 1]).collect();
    let Some(&last) = spans.last() else {
        return Err(CertifyDecline::MalformedNurbs);
    };
    let locate = |t: f64| {
        spans
            .iter()
            .copied()
            .find(|&k| t < knots[k + 1])
            .unwrap_or(last)
    };
    let (a, b) = (locate(x.lo()), locate(x.hi()));
    if a == b {
        return Ok(a);
    }
    // x.hi sitting exactly on the knot that closes x.lo's span belongs
    // to x.lo's span (closed span).
    if x.hi() == knots[a + 1] {
        return Ok(a);
    }
    Err(CertifyDecline::SpanStraddle)
}

/// Euclidean partials from homogeneous ones by the Leibniz quotient:
/// `S_kl = (A_kl − Σ_{(i,j)≠0} C(k,i) C(l,j) w_ij S_{k−i,l−j}) / w`,
/// over the orders `homogeneous` holds (a prefix of [`JET_ORDERS`]; the
/// ordering puts every term's lower partials before it).
pub(super) fn rational_quotient(homogeneous: &[Coef<4>]) -> Result<SurfaceJet, CertifyDecline> {
    let w = homogeneous[jet_slot(0, 0)][3];
    if w.contains_zero() || !w.is_finite() {
        return Err(CertifyDecline::DenominatorContainsZero);
    }
    let binom = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, m| acc * (n - m) as f64 / (m + 1) as f64)
    };
    let order = JET_ORDERS[..homogeneous.len().clamp(1, JET_ORDERS.len())]
        .last()
        .map_or(0, |&(a, b)| a + b);
    let mut jet = SurfaceJet::entire().truncated(order);
    for &(k, l) in JET_ORDERS[..jet_slots(order)].iter() {
        let a = homogeneous[jet_slot(k, l)];
        let mut acc = IntervalVec3::new(a[0], a[1], a[2]);
        for i in 0..=k {
            for j in 0..=l {
                if i == 0 && j == 0 {
                    continue;
                }
                let c = binom(k, i) * binom(l, j);
                let wij = homogeneous[jet_slot(i, j)][3];
                acc = acc - jet.partial(k - i, l - j).scale(wij * Interval::point(c));
            }
        }
        jet.set(
            k,
            l,
            IntervalVec3::new(acc.x.div(w), acc.y.div(w), acc.z.div(w)),
        );
    }
    Ok(jet)
}
