//! A cell of a spline surface as polynomials in two variables, held by
//! their Bernstein coefficients in intervals.

use popkern_math::interval::Interval;

use super::components;
use crate::geometry::certify::bernstein::{Coef, bspline_blossom};
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::{Point3, Vec3};

/// One polynomial of degree `(p, q)`: `(p + 1)(q + 1)` coefficients, the
/// second direction running fastest.
#[derive(Debug, Clone)]
pub(super) struct Net {
    degree: (usize, usize),
    of: Vec<Interval>,
}

impl Net {
    /// An enclosure of the polynomial's values over the cell.
    pub(super) fn hull(&self) -> Interval {
        let first = self.of.first().copied().unwrap_or(Interval::ENTIRE);
        self.of.iter().fold(first, |h, c| h.hull(*c))
    }

    fn with(&self, other: &Net, f: impl Fn(Interval, Interval) -> Interval) -> Net {
        debug_assert_eq!(self.degree, other.degree);
        Net {
            degree: self.degree,
            of: self
                .of
                .iter()
                .zip(&other.of)
                .map(|(a, b)| f(*a, *b))
                .collect(),
        }
    }

    pub(super) fn plus(&self, other: &Net) -> Net {
        self.with(other, |a, b| a + b)
    }

    pub(super) fn minus(&self, other: &Net) -> Net {
        self.with(other, |a, b| a - b)
    }

    pub(super) fn scaled(&self, by: Interval) -> Net {
        Net {
            degree: self.degree,
            of: self.of.iter().map(|c| *c * by).collect(),
        }
    }

    pub(super) fn times(&self, other: &Net) -> Net {
        let ((p, q), (r, s)) = (self.degree, other.degree);
        let (du, dv) = (p + r, q + s);
        let mut of = vec![Interval::point(0.0); (du + 1) * (dv + 1)];
        for i in 0..=p {
            for k in 0..=r {
                let cu = choose(p, i) * choose(r, k);
                for j in 0..=q {
                    let a = self.of[i * (q + 1) + j].scale(cu * choose(q, j));
                    for l in 0..=s {
                        let b = other.of[k * (s + 1) + l].scale(choose(s, l));
                        let at = (i + k) * (dv + 1) + j + l;
                        of[at] = of[at] + a * b;
                    }
                }
            }
        }
        for i in 0..=du {
            for j in 0..=dv {
                let share = Interval::point(choose(du, i) * choose(dv, j));
                of[i * (dv + 1) + j] = of[i * (dv + 1) + j] / share;
            }
        }
        Net {
            degree: (du, dv),
            of,
        }
    }
}

/// A binomial coefficient: a whole number, exact far past any degree here.
fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// A cell of a rational surface: its position times its weight, from a
/// centre, and its weight.
#[derive(Debug, Clone)]
pub(super) struct Patch {
    xyz: [Net; 3],
    pub(super) w: Net,
}

impl Patch {
    /// The component along `d`.
    pub(super) fn along(&self, d: Vec3) -> Net {
        let [x, y, z] = components(&d).map(Interval::point);
        self.xyz[0]
            .scaled(x)
            .plus(&self.xyz[1].scaled(y))
            .plus(&self.xyz[2].scaled(z))
    }

    /// The square of the distance from the centre.
    pub(super) fn square_length(&self) -> Net {
        let [x, y, z] = &self.xyz;
        x.times(x).plus(&y.times(y)).plus(&z.times(z))
    }

    /// The distance from `other` at like parameters, times both weights.
    pub(super) fn apart(&self, other: &Patch) -> Interval {
        let sum = (0..3).fold(Interval::point(0.0), |sum, k| {
            let ours = self.xyz[k].times(&other.w);
            let theirs = other.xyz[k].times(&self.w);
            sum + ours.minus(&theirs).hull().sqr()
        });
        sum.sqrt()
    }

    /// Whether the cell lies wholly outside `area`; both read from `centre`.
    pub(super) fn misses(&self, area: &Aabb, centre: Point3) -> bool {
        let w = self.w.hull();
        if w.lo() <= 0.0 {
            return false;
        }
        let ends = [
            (area.min.x - centre.x, area.max.x - centre.x),
            (area.min.y - centre.y, area.max.y - centre.y),
            (area.min.z - centre.z, area.max.z - centre.z),
        ];
        self.xyz.iter().zip(ends).any(|(net, (lo, hi))| {
            let at = net.hull() / w;
            at.hi() < lo || at.lo() > hi
        })
    }
}

/// The breaks of the surface's knots inside `window`, with its two ends.
pub(super) fn breaks(s: &NurbsSurface, along_u: bool, window: (f64, f64)) -> Vec<f64> {
    let (knots, degree, count) = if along_u {
        (&s.knots_u, s.degree_u, s.num_u)
    } else {
        (&s.knots_v, s.degree_v, s.num_v)
    };
    let (Some(&start), Some(&end)) = (knots.get(degree), knots.get(count)) else {
        return Vec::new();
    };
    let (lo, hi) = (window.0.max(start), window.1.min(end));
    let mut out = vec![lo];
    out.extend(knots.iter().copied().filter(|k| lo < *k && *k < hi));
    out.push(hi);
    out.dedup();
    out
}

/// The surface over `cell` (`[u0, u1, v0, v1]`, inside one knot span each
/// way), its positions from `centre`.
pub(super) fn patch_over(s: &NurbsSurface, cell: [f64; 4], centre: Point3) -> Option<Patch> {
    patch_like(s, cell, false, centre)
}

/// The surface over the cell whose first pair of ends runs along u, or along
/// v when `swapped`; an end pair may run backwards.
pub(super) fn patch_like(
    s: &NurbsSurface,
    [a0, a1, b0, b1]: [f64; 4],
    swapped: bool,
    centre: Point3,
) -> Option<Patch> {
    let (u, v) = if swapped {
        ((b0, b1), (a0, a1))
    } else {
        ((a0, a1), (b0, b1))
    };
    let (p, q) = (s.degree_u, s.degree_v);
    let span_u = span(&s.knots_u, p, s.num_u, 0.5 * (u.0 + u.1))?;
    let span_v = span(&s.knots_v, q, s.num_v, 0.5 * (v.0 + v.1))?;
    // Rows along v first, then across them.
    let rows: Vec<Vec<Coef<4>>> = (0..=p)
        .map(|i| {
            let row: Vec<Coef<4>> = (0..=q)
                .map(|j| {
                    let at = (span_u - p + i) * s.num_v + span_v - q + j;
                    homogeneous(&s.control_points[at], s.weights[at], centre)
                })
                .collect();
            ends_to_net(q, &s.knots_v, span_v, &row, v)
        })
        .collect();
    let columns: Vec<Vec<Coef<4>>> = (0..=q)
        .map(|j| {
            let column: Vec<Coef<4>> = rows.iter().map(|r| r[j]).collect();
            ends_to_net(p, &s.knots_u, span_u, &column, u)
        })
        .collect();
    let net = |k: usize| {
        let of = if swapped {
            columns
                .iter()
                .flat_map(|c| c.iter().map(|x| x[k]))
                .collect()
        } else {
            (0..=p)
                .flat_map(|i| columns.iter().map(move |c| c[i][k]))
                .collect()
        };
        let degree = if swapped { (q, p) } else { (p, q) };
        Net { degree, of }
    };
    Some(Patch {
        xyz: [net(0), net(1), net(2)],
        w: net(3),
    })
}

fn homogeneous(p: &Point3, w: f64, centre: Point3) -> Coef<4> {
    let w = Interval::point(w);
    let from = |x: f64, c: f64| (Interval::point(x) - Interval::point(c)) * w;
    [
        from(p.x, centre.x),
        from(p.y, centre.y),
        from(p.z, centre.z),
        w,
    ]
}

/// The Bernstein coefficients over `[ends.0, ends.1]` of the spline's piece
/// on `span`.
fn ends_to_net(
    degree: usize,
    knots: &[f64],
    span: usize,
    control: &[Coef<4>],
    ends: (f64, f64),
) -> Vec<Coef<4>> {
    (0..=degree)
        .map(|j| {
            let mut args = vec![ends.0; degree - j];
            args.resize(degree, ends.1);
            bspline_blossom(degree, knots, span, control, &args)
        })
        .collect()
}

/// The knot span holding `t`.
fn span(knots: &[f64], degree: usize, count: usize, t: f64) -> Option<usize> {
    (degree..count).find(|&k| {
        knots.get(k).is_some_and(|a| *a <= t) && knots.get(k + 1).is_some_and(|b| t < *b)
    })
}
