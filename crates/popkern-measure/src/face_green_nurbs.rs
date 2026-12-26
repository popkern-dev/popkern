//! Exact area and divergence term of a trimmed free-form face: NURBS
//! (PK-1455) and Gregory corner patches.
//!
//! By Green's theorem the integral of `f(u, v)` over a chart region is
//! `−∮ G(u, v) du` along its trims, with `G(u, v)` the integral of `f`
//! from the chart's low row up to `v`. The trims are integrated as they
//! are, never chorded: a measuring mesh's quadrature ends on straight
//! chords patched by slivers, and two balls' common read 1.3e-5 off
//! between a chord and a fiftieth of it. A corner patch is one span each
//! way: over a mesh, a box with curvature-continuous rounds spent seconds
//! on eight of them, most of the generated corpus's measuring.
//!
//! `v` is taken as the direction the chart does not close along (the
//! roles swap on a chart closed along `v`). Each loop is closed in the
//! chart by the straight run from one trim's end to the next one's
//! start on its nearest branch: nothing at a regular vertex, the
//! collapsed row at a pole. On a closed chart a loop round the far pole
//! leaves the integral short or over by whole surfaces, which the area,
//! in `(0, whole]`, says for both. A chart closed both ways, a trim
//! without a pcurve and a loop that does not close decline.

use crate::body_quadrature::Integrand;
use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::chart::ops::aligned;
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::resolution;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// A face's integrals over its chart region.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TrimIntegrals {
    /// `⅓ ∬ p · (∂u × ∂v) du dv`: the divergence term about the chart's
    /// own normal.
    pub(crate) divergence: f64,
    /// `∬ |∂u × ∂v| du dv`.
    pub(crate) area: f64,
}

/// `[divergence, area]`, as the quadratures sum them.
type Pair = [f64; 2];

fn add(a: Pair, b: Pair, weight: f64) -> Pair {
    [a[0] + weight * b[0], a[1] + weight * b[1]]
}

/// Gauss–Legendre nodes and weights on [−1, 1], 8 points.
const GAUSS: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

/// Kronrod's 7-point extension of the 3-point Gauss rule: node, its
/// weight, and its weight in the Gauss rule.
const KRONROD: [(f64, f64, f64); 4] = [
    (0.0, 0.450_916_538_658_474_14, 8.0 / 9.0),
    (0.434_243_749_346_802_56, 0.401_397_414_775_962_2, 0.0),
    (0.774_596_669_241_483_4, 0.268_488_089_868_333_44, 5.0 / 9.0),
    (0.960_491_268_708_020_3, 0.104_656_226_026_467_27, 0.0),
];

/// The two rules' disagreement on a panel, relative to the face's scale,
/// at which the panel stands (the 7-point value is far closer than that).
const AGREEMENT: f64 = 1e-11;
/// The same where the value only tells one chart region from another.
const ROUGH_AGREEMENT: f64 = 1e-4;
/// Halvings of a trim panel (a kink of the surface inside one).
const DEPTH: u32 = 12;
/// Halvings that place a knot's crossing: a double's digits.
const HALVINGS: usize = 52;
/// Most panels a span up is summed in, and the spans along it is probed at.
const MOST_PANELS: u32 = 16;
const PROBES: usize = 6;
/// Panels of a trim that carries no knots.
const KNOTLESS_PANELS: usize = 8;
/// The share of a closed surface within which a region's area is all of
/// it or none (the integrals' own agreement, summed over their panels).
const WHOLE_BAND: f64 = 1e-9;
/// Largest gap in space between one trim's end and the next one's start,
/// in resolutions: past it the loop is not the chart region's boundary.
const CLOSED_WITHIN: f64 = 1e4;

/// A free-form chart read as `along × up`, `up` the direction it does not
/// close along.
struct Chart<'a> {
    surface: &'a SurfaceGeometry,
    descriptor: &'a ChartDescriptor,
    /// Whether `up` is `u`.
    swapped: bool,
    along: (f64, f64),
    /// The knots of each direction, without repeats.
    along_knots: Vec<f64>,
    up_knots: Vec<f64>,
    /// The panels each span up is summed in ([`Chart::resolve`]).
    panels: Vec<u32>,
}

impl<'a> Chart<'a> {
    fn new(surface: &'a SurfaceGeometry, descriptor: &'a ChartDescriptor) -> Option<Self> {
        if descriptor.u.is_some() && descriptor.v.is_some() {
            return None;
        }
        let swapped = descriptor.v.is_some();
        let (u, v) = descriptor.domain;
        let spans = |knots: &[f64], (lo, hi): (f64, f64)| -> Vec<f64> {
            let inside = knots.iter().copied().filter(|&k| k > lo && k < hi);
            let mut out: Vec<f64> = std::iter::once(lo).chain(inside).collect();
            out.push(hi);
            out.dedup();
            out
        };
        let (ku, kv) = match surface {
            SurfaceGeometry::Nurbs(n) => (spans(&n.knots_u, u), spans(&n.knots_v, v)),
            SurfaceGeometry::Gregory(_) => (spans(&[], u), spans(&[], v)),
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::PolyhedralSpline(_) => return None,
        };
        let (along, along_knots, up_knots) = if swapped { (v, kv, ku) } else { (u, ku, kv) };
        Some(Self {
            surface,
            descriptor,
            swapped,
            along,
            along_knots,
            panels: vec![1; up_knots.len() - 1],
            up_knots,
        })
    }

    /// Splits each span up until the rule over it and over its halves
    /// agree within `allowance` at the probes along: a polynomial surface's
    /// divergence is exact in one panel, a rational one's and any area
    /// element (a root) are not (a paraboloid's wall read 3e-9 short).
    fn resolve(&mut self, allowance: Pair) {
        let step = (self.along_knots.len() - 1).div_ceil(PROBES);
        let probes: Vec<f64> = self
            .along_knots
            .windows(2)
            .step_by(step)
            .flat_map(|w| [0.0, 0.4].map(|f| w[0] + f * (w[1] - w[0])))
            .collect();
        let width = self.along.1 - self.along.0;
        for k in 0..self.panels.len() {
            let span = (self.up_knots[k], self.up_knots[k + 1]);
            while self.panels[k] < MOST_PANELS {
                let n = self.panels[k];
                let agreed = probes.iter().all(|&a| {
                    let (one, two) = (self.span(a, span, n), self.span(a, span, 2 * n));
                    (0..2).all(|i| (one[i] - two[i]).abs() * width <= allowance[i])
                });
                if agreed {
                    break;
                }
                self.panels[k] = 2 * n;
            }
        }
    }

    /// The density integrated over `(lo, hi)` up, in `panels` panels.
    fn span(&self, along: f64, (lo, hi): (f64, f64), panels: u32) -> Pair {
        let half = 0.5 * (hi - lo) / f64::from(panels);
        let mut sum = [0.0; 2];
        for k in 0..panels {
            let mid = lo + half * f64::from(2 * k + 1);
            for (x, wt) in GAUSS {
                sum = add(sum, self.density(along, mid - half * x), wt * half);
                sum = add(sum, self.density(along, mid + half * x), wt * half);
            }
        }
        sum
    }

    /// `[⅓ p · n, |n|]` at `(along, up)`, `n = ∂u × ∂v`.
    fn density(&self, along: f64, up: f64) -> Pair {
        let (lo, hi) = self.along;
        let closed = self.descriptor.u.or(self.descriptor.v);
        let a = match closed {
            Some(c) if along < lo || along > hi => lo + (along - lo).rem_euclid(c.period),
            _ => along,
        };
        let (u, v) = if self.swapped { (up, a) } else { (a, up) };
        let (p, du, dv) = self.surface.point_and_first_partials(u, v);
        let n = du.cross(&dv);
        [Vec3::new(p.x, p.y, p.z).dot(&n) / 3.0, n.length()]
    }

    /// The density integrated from the low row up to `up`.
    fn column(&self, along: f64, up: f64) -> Pair {
        let mut sum = [0.0; 2];
        let last = self.up_knots.len() - 2;
        for (k, w) in self.up_knots.windows(2).enumerate() {
            let (lo, mut hi) = (w[0], w[1]);
            // The ends' spans run on past the domain by a trim's rounding.
            if up <= hi || k == last {
                hi = up;
            }
            // Part of a span takes its share of the panels.
            let share = ((hi - lo) / (w[1] - w[0])).abs().min(1.0);
            let panels = (share * f64::from(self.panels[k])).ceil().max(1.0) as u32;
            sum = add(sum, self.span(along, (lo, hi), panels), 1.0);
            if up <= w[1] {
                break;
            }
        }
        sum
    }

    /// The whole closed surface's integrals: its top row's.
    fn whole(&self, allowance: Pair) -> Pair {
        let top = self.up_knots[self.up_knots.len() - 1];
        let at = |along: f64| {
            if self.swapped {
                ((top, along), (0.0, 1.0))
            } else {
                ((along, top), (1.0, 0.0))
            }
        };
        self.along_knots.windows(2).fold([0.0; 2], |sum, w| {
            add(sum, self.path(&at, (w[0], w[1]), allowance, DEPTH), 1.0)
        })
    }

    /// `(along, up)` of a chart point.
    fn read(&self, q: (f64, f64)) -> (f64, f64) {
        if self.swapped { (q.1, q.0) } else { q }
    }

    /// `∫ G d(along)` over `[a, b]` of a chart path `at(t)` giving the
    /// chart point and its derivative: the two rules agreeing within
    /// `allowance`, or the panel halved.
    fn path(
        &self,
        at: &dyn Fn(f64) -> ((f64, f64), (f64, f64)),
        (a, b): (f64, f64),
        allowance: Pair,
        depth: u32,
    ) -> Pair {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        let (mut fine, mut coarse) = ([0.0; 2], [0.0; 2]);
        for (x, kronrod, gauss) in KRONROD {
            let sides: &[f64] = if x == 0.0 { &[0.0] } else { &[-1.0, 1.0] };
            for side in sides {
                let (q, d) = at(mid + side * half * x);
                let ((along, up), (rate, _)) = (self.read(q), self.read(d));
                if rate == 0.0 {
                    continue;
                }
                let value = self.column(along, up);
                fine = add(fine, value, kronrod * half * rate);
                coarse = add(coarse, value, gauss * half * rate);
            }
        }
        let agreed = (0..2).all(|k| (fine[k] - coarse[k]).abs() <= allowance[k]);
        if agreed || depth == 0 {
            return fine;
        }
        let left = self.path(at, (a, mid), allowance, depth - 1);
        add(left, self.path(at, (mid, b), allowance, depth - 1), 1.0)
    }

    /// `∫ G d(along)` along a trim.
    fn trim(&self, pc: &Pcurve, allowance: Pair) -> Pair {
        let (t0, t1) = pc.parameter_range();
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let mut breaks = vec![lo];
        match pc.as_nurbs() {
            Some(n) => breaks.extend(n.knots.iter().copied().filter(|&k| k > lo && k < hi)),
            None => breaks.extend(
                (1..KNOTLESS_PANELS).map(|k| lo + (hi - lo) * k as f64 / KNOTLESS_PANELS as f64),
            ),
        }
        breaks.push(hi);
        breaks.dedup();
        let at = |t: f64| {
            let (p, d) = (pc.point_at(t), pc.tangent_at(t));
            ((p.x, p.y), (d.x, d.y))
        };
        let sum = self.run(&at, &breaks, allowance);
        if t1 < t0 { [-sum[0], -sum[1]] } else { sum }
    }

    /// `∫ G d(along)` along the straight run closing `from` onto the
    /// nearest branch of `to`, `None` where neither the two chart points
    /// nor the run stand at one place in space.
    fn closing(&self, from: (f64, f64), to: (f64, f64), allowance: Pair) -> Option<Pair> {
        let to = aligned(self.descriptor, to, from);
        let d = (to.0 - from.0, to.1 - from.1);
        if d == (0.0, 0.0) {
            return Some([0.0; 2]);
        }
        let place = |f: f64| {
            let (along, up) = self.read((from.0 + f * d.0, from.1 + f * d.1));
            self.place(along, up)
        };
        let reach = CLOSED_WITHIN * resolution::linear();
        if place(0.0).distance_to(&place(1.0)) > reach
            || place(0.0).distance_to(&place(0.5)) > reach
        {
            return None;
        }
        let at = |f: f64| ((from.0 + f * d.0, from.1 + f * d.1), d);
        Some(self.run(&at, &[0.0, 1.0], allowance))
    }

    /// [`Self::path`] over the panels between `breaks`, cut again where the
    /// path crosses a knot of the surface. The density jumps at one (a
    /// rational circle's arcs run at their own speeds), and a jump past a
    /// panel's outermost point is seen by neither rule: a rod's rim read
    /// 4.6e-6 short where the two agreed (corpus CR-V 16151).
    fn run(
        &self,
        at: &dyn Fn(f64) -> ((f64, f64), (f64, f64)),
        breaks: &[f64],
        allowance: Pair,
    ) -> Pair {
        let mut sum = [0.0; 2];
        for w in breaks.windows(2) {
            let mut from = w[0];
            for to in self.crossings(at, (w[0], w[1])).into_iter().chain([w[1]]) {
                sum = add(sum, self.path(at, (from, to), allowance, DEPTH), 1.0);
                from = to;
            }
        }
        sum
    }

    /// Where the path crosses the surface's knots inside `(a, b)`, in order:
    /// between the ends and the quarter points a coordinate changing sides.
    fn crossings(
        &self,
        at: &dyn Fn(f64) -> ((f64, f64), (f64, f64)),
        (a, b): (f64, f64),
    ) -> Vec<f64> {
        let stations: [f64; 5] = std::array::from_fn(|k| a + (b - a) * k as f64 / 4.0);
        let read = |t: f64| self.read(at(t).0);
        let places = stations.map(read);
        let period = self.descriptor.u.or(self.descriptor.v).map(|c| c.period);
        let mut out = Vec::new();
        let mut cross = |knot: f64, of: fn((f64, f64)) -> f64| {
            for k in 0..4 {
                let (mut lo, mut hi) = (stations[k], stations[k + 1]);
                let below = of(places[k]) < knot;
                if below == (of(places[k + 1]) < knot) {
                    continue;
                }
                for _ in 0..HALVINGS {
                    let mid = 0.5 * (lo + hi);
                    if (of(read(mid)) < knot) == below {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                out.push(0.5 * (lo + hi));
            }
        };
        for &knot in &self.up_knots {
            cross(knot, |p| p.1);
        }
        let reach =
            |pick: fn(f64, f64) -> f64, seed: f64| places.iter().map(|p| p.0).fold(seed, pick);
        let (least, most) = (
            reach(f64::min, f64::INFINITY),
            reach(f64::max, f64::NEG_INFINITY),
        );
        for &knot in &self.along_knots {
            let turns = period.map_or(0..=0, |p| {
                ((least - knot) / p).ceil() as i64..=((most - knot) / p).floor() as i64
            });
            for turn in turns {
                cross(knot + turn as f64 * period.unwrap_or(0.0), |p| p.0);
            }
        }
        out.retain(|&t| t > a && t < b);
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
    }

    /// The surface point at `(along, up)`.
    fn place(&self, along: f64, up: f64) -> Point3 {
        let (lo, hi) = self.along;
        let closed = self.descriptor.u.or(self.descriptor.v);
        let a = match closed {
            Some(c) if along < lo || along > hi => lo + (along - lo).rem_euclid(c.period),
            _ => along,
        };
        let (u, v) = if self.swapped { (up, a) } else { (a, up) };
        self.surface.point_at(u, v)
    }
}

/// The area and divergence term of a trimmed free-form face over its
/// pcurves, `None` for another surface or where the trims do not bound a
/// region of the chart (see the module notes).
///
/// `want` is what the caller reads to the full agreement. Asked for the
/// volume term, the area of a chart without poles only tells the region
/// from another, and stands at a rough agreement: the root in it takes
/// several times the points the polynomial beside it does.
pub(crate) fn trim_integrals(
    brep: &BRep,
    face: FaceHandle,
    want: Integrand,
) -> Option<TrimIntegrals> {
    let f = brep.faces.get(face)?;
    let sof = f.surface.as_ref()?;
    let descriptor = ChartDescriptor::of(&sof.geometry, &Tolerance::default());
    let mut chart = Chart::new(&sof.geometry, &descriptor)?;
    let extent = brep.face_extent_box(face)?;
    let size = extent.min.distance_to(&extent.max);
    let far = [extent.min, extent.max]
        .iter()
        .map(|p| Vec3::new(p.x, p.y, p.z).length())
        .fold(size, f64::max);
    // On a chart with a pole the area counts whole surfaces, exactly.
    let area = match want {
        Integrand::Volume if descriptor.singular_rows.is_empty() => ROUGH_AGREEMENT,
        Integrand::Volume | Integrand::Area => AGREEMENT,
    };
    let allowance = [AGREEMENT * size * size * far / 3.0, area * size * size];
    chart.resolve(allowance);
    let mut sum = [0.0; 2];
    for l in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
        let start = brep.loops.get(l)?.half_edge;
        let mut trims = Vec::new();
        let mut h = start;
        for _ in 0..=brep.half_edges.len() {
            let he = brep.half_edges.get(h)?;
            trims.push(brep.face_use_pcurve(face, h).or(he.pcurve.as_ref())?);
            h = he.next;
            if h == start {
                break;
            }
        }
        for (k, pc) in trims.iter().enumerate() {
            let next = trims[(k + 1) % trims.len()];
            let (end, resume) = (
                pc.point_at(pc.parameter_range().1),
                next.point_at(next.parameter_range().0),
            );
            sum = add(sum, chart.trim(pc, allowance), 1.0);
            sum = add(
                sum,
                chart.closing((end.x, end.y), (resume.x, resume.y), allowance)?,
                1.0,
            );
        }
    }
    // `−∮ G du` for a counter-clockwise loop, `+∮` with the axes swapped;
    // the kernel's flag says the loops run counter-clockwise.
    let sign = if sof.orientation == chart.swapped {
        1.0
    } else {
        -1.0
    };
    let mut out = [sign * sum[0], sign * sum[1]];
    // Only a loop round a pole leaves whole surfaces to say: a tube's
    // wall is a whole surface, read a rounding past itself.
    if !descriptor.singular_rows.is_empty() && (descriptor.u.is_some() || descriptor.v.is_some()) {
        let whole = chart.whole(allowance);
        let extra = (out[1] / whole[1] - WHOLE_BAND).ceil() - 1.0;
        out = add(out, whole, -extra);
    }
    (out[1] > 0.0 && out[0].is_finite() && out[1].is_finite()).then_some(TrimIntegrals {
        divergence: out[0],
        area: out[1],
    })
}

#[cfg(test)]
#[path = "face_green_nurbs_tests.rs"]
mod tests;
