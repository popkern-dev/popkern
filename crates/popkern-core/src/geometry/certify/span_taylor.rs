//! Enclosure of a span's partials over a small box from their values at its
//! middle.
//!
//! Restricting every partial net to a box costs the same however small the
//! box is, and a curve's proof asks for a box a few steps long, thousands of
//! times over one patch. Taylor's theorem needs less: the partials at the
//! middle, up to one order short of the last, and the last order's range over
//! the whole span, taken once. Its share of the answer falls with the sixth
//! power of the box's size.

use super::super::bernstein::{self, Coef};
use super::super::surface_jet::{JET_ORDERS, JET_SLOTS, MAX_JET_ORDER, jet_slot, jet_slots};
use super::SpanNets;
use popkern_math::interval::Interval;

const NOTHING: Coef<4> = [Interval::ZERO; 4];

/// How far past its span, as a share of it, a box may reach: a curve on a
/// patch's edge strays off it by rounding.
const PAST_THE_SPAN: f64 = 1.0 / 64.0;

/// The partials of the highest order over the whole span and a little past
/// it, by the second index.
pub(super) type LastOrder = [Coef<4>; MAX_JET_ORDER + 1];

/// The partials under the highest order at one place.
pub(super) type AtPlace = [Coef<4>; JET_SLOTS];

/// How near a box's middle, as a share of the box, a place already read
/// must be to stand for it.
const STANDS_FOR_THE_MIDDLE: f64 = 1.0 / 16.0;

impl SpanNets {
    /// The homogeneous partials to `order` (under [`MAX_JET_ORDER`]) over the
    /// box, its ends given in the span's own parameters; `None` where the box
    /// leaves the span.
    pub(super) fn near(&mut self, u: Interval, v: Interval, order: usize) -> Option<Vec<Coef<4>>> {
        let covered = |x: Interval| x.lo() >= -PAST_THE_SPAN && x.hi() <= 1.0 + PAST_THE_SPAN;
        if !covered(u) || !covered(v) || order >= MAX_JET_ORDER {
            return None;
        }
        let last = self.last_order();
        // Taylor's theorem holds from any place in the box. A piece of a
        // curve asks twice, over it and at its middle.
        let beside = |x: Interval, at: f64| {
            x.contains(at) && (x.mid() - at).abs() <= STANDS_FOR_THE_MIDDLE * x.width()
        };
        let ((mid_u, mid_v), at_middle) = match self.read_at {
            Some(read) if beside(u, read.0.0) && beside(v, read.0.1) => read,
            _ => {
                let middle = (u.mid(), v.mid());
                *self
                    .read_at
                    .insert((middle, self.at_point(middle.0, middle.1)))
            }
        };
        let width = |(a, b): (f64, f64)| Interval::point(b) - Interval::point(a);
        let steps_u = powers((u - Interval::point(mid_u)) * width(self.u));
        let steps_v = powers((v - Interval::point(mid_v)) * width(self.v));
        let over = |&(a, b): &(usize, usize)| {
            let mut sum = NOTHING;
            for &(i, j) in &JET_ORDERS[..jet_slots(MAX_JET_ORDER - a - b)] {
                let slot = (a + i, b + j);
                let value = if slot.0 + slot.1 == MAX_JET_ORDER {
                    &last[slot.1]
                } else {
                    &at_middle[jet_slot(slot.0, slot.1)]
                };
                let weight = steps_u[i] * steps_v[j];
                for (sum, value) in sum.iter_mut().zip(value) {
                    *sum = *sum + weight * *value;
                }
            }
            sum
        };
        Some(JET_ORDERS[..jet_slots(order)].iter().map(over).collect())
    }

    fn last_order(&mut self) -> LastOrder {
        if let Some(last) = &self.last {
            return *last;
        }
        self.differentiate_to(JET_SLOTS);
        let (from, to) = (
            Interval::point(-PAST_THE_SPAN),
            Interval::point(1.0 + PAST_THE_SPAN),
        );
        let last = std::array::from_fn(|b| {
            let net = &self.nets[jet_slot(MAX_JET_ORDER - b, b)];
            let rows: Vec<Vec<Coef<4>>> = net
                .iter()
                .filter(|row| !row.is_empty())
                .map(|row| bernstein::restrict(row, from, to))
                .collect();
            let mut range: Option<Coef<4>> = None;
            for column in super::transpose(&rows) {
                for c in bernstein::restrict(&column, from, to) {
                    range = Some(range.map_or(c, |r| std::array::from_fn(|k| r[k].hull(c[k]))));
                }
            }
            range.unwrap_or(NOTHING)
        });
        self.last = Some(last);
        last
    }

    /// The partials under the highest order at one point: each `u` partial's
    /// net summed across `u`, then differentiated and summed along `v`.
    fn at_point(&self, u: f64, v: f64) -> AtPlace {
        let width_v = Interval::point(self.v.1) - Interval::point(self.v.0);
        let mut out = [NOTHING; JET_SLOTS];
        for a in 0..MAX_JET_ORDER {
            let net = &self.nets[jet_slot(a, 0)];
            let shares = shares(net.len(), u);
            let mut line = vec![NOTHING; net.first().map_or(0, Vec::len)];
            for (row, share) in net.iter().zip(&shares) {
                for (sum, c) in line.iter_mut().zip(row) {
                    add_scaled(sum, c, *share);
                }
            }
            for b in 0..MAX_JET_ORDER - a {
                if b > 0 {
                    line = bernstein::derivative_net(&line, width_v);
                }
                let value = &mut out[jet_slot(a, b)];
                for (c, share) in line.iter().zip(self::shares(line.len(), v)) {
                    add_scaled(value, c, share);
                }
            }
        }
        out
    }
}

fn add_scaled(sum: &mut Coef<4>, c: &Coef<4>, share: Interval) {
    for (sum, c) in sum.iter_mut().zip(c) {
        *sum = *sum + *c * share;
    }
}

/// The share of each of `count` coefficients in the value at `t` (the
/// Bernstein polynomials of degree `count - 1`).
fn shares(count: usize, t: f64) -> Vec<Interval> {
    let t = Interval::point(t);
    let rest = Interval::point(1.0) - t;
    let mut out: Vec<Interval> = Vec::with_capacity(count);
    for n in 0..count {
        let mut carried = Interval::ZERO;
        for share in &mut out {
            let whole = *share;
            *share = whole * rest + carried;
            carried = whole * t;
        }
        out.push(if n == 0 {
            Interval::point(1.0)
        } else {
            carried
        });
    }
    out
}

/// `step^k / k!` up to the highest order.
fn powers(step: Interval) -> [Interval; MAX_JET_ORDER + 1] {
    let mut out = [Interval::point(1.0); MAX_JET_ORDER + 1];
    for k in 1..out.len() {
        out[k] = out[k - 1] * step / Interval::point(k as f64);
    }
    out
}
