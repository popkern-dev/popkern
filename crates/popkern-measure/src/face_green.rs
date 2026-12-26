//! Exact area of a trimmed cylinder, cone, sphere or torus face
//! (PK-935, PK-939).
//!
//! On these surfaces the area element depends on v alone, `g(v) du dv`,
//! so by Green's theorem the area of a chart region is the boundary
//! integral `−∮ G(v) du` with `G' = g`. Three facts make it exact on
//! any trim, folded seams and pole visits included:
//! - Shifting a pcurve by a period leaves `∫ G(v) du` unchanged, so
//!   each half-edge's pcurve integrates as written, on whatever branch.
//! - Between one pcurve's end and the next one's start the loop runs
//!   along an iso-row in the chart: nothing at a regular vertex (the
//!   wrapped gap is zero), the pole row at a cone apex or sphere pole.
//!   The row contributes `−G(v)·Δu`.
//! - `G` is taken to vanish at a pole, so a cone's apex row costs
//!   nothing. A sphere's other pole row costs `G(π)·P = 4πr²`, the
//!   whole sphere, per period it runs: the region's area is exact
//!   modulo the sphere, and a face's area lies in (0, 4πr²].
//! - A torus's `G = rR·v + r²·sin v` gains `2πrR` per period of its
//!   periodic v: each pcurve is lifted in v to resume where the last
//!   ended, and a loop winding the tube adds a term for its winding.
//!   The area is exact modulo the torus, as the sphere's is.
//!
//! Each edge integrates by Gauss–Legendre on each knot span (on
//! several panels for analytic curves) along whichever of its pcurve
//! and its 3D curve sits nearer the true trim, the intersection with
//! the neighbouring face's surface: neither is always the better (a
//! plane-cut sphere's hole pcurve is a polyline whose chords sag 1e-7
//! where its circle is exact; a cone wall's notch pcurves are exact where its arcs sit
//! 1e-10 off). The area is exact to that trim's accuracy. Measured before: a notched cone wall and a 7/8
//! sphere face read their measuring mesh, 1.4e-4 relative off.

use popkern_core::geometry::Point3;
use popkern_core::geometry::analytic_surfaces::analytic_signed_distance;
use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::chart::ops::{aligned, shift_toward, singular_point_near};
use popkern_core::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::uv_projection::project_point_to_uv_analytic;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};
use popkern_math::PortableMath;

#[path = "face_green_nurbs.rs"]
mod nurbs;
pub(crate) use nurbs::trim_integrals;

/// Gauss–Legendre nodes and weights on [−1, 1], 16 points.
const GL16: [(f64, f64); 8] = [
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_6),
    (0.458_016_777_657_227_4, 0.169_156_519_395_002_5),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_7),
    (0.755_404_408_355_003, 0.124_628_971_255_533_9),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_89),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_09),
];
/// Panels per analytic (knotless) pcurve.
const ANALYTIC_PANELS: usize = 16;

/// The antiderivative `G` of a surface's area element, vanishing at the
/// chart's pole.
#[derive(Clone, Copy)]
enum Antiderivative {
    /// `r·v`.
    Cylinder(f64),
    /// `k·v²/2`, `k = tan α / cos α`.
    Cone(f64),
    /// `r²·(1 − cos v)`.
    Sphere(f64),
    /// `rR·v + r²·sin v` for `(rR, r²)`: not periodic in the periodic
    /// v, so loops integrate lifted (see [`Self::v_period_step`]).
    Torus(f64, f64),
    /// The torus's radial moment `∬ (r + R·cos v) dA` for `(R, r)`: what
    /// `⅓ ∬ (p − c) · n dA` integrates about its centre.
    TorusMoment(f64, f64),
}

impl Antiderivative {
    fn of(surface: &SurfaceGeometry) -> Option<Self> {
        match *surface {
            SurfaceGeometry::Cylinder { radius, .. } => Some(Self::Cylinder(radius)),
            SurfaceGeometry::Cone { half_angle, .. } => {
                Some(Self::Cone(half_angle.ptan() / half_angle.pcos()))
            }
            SurfaceGeometry::Sphere { radius, .. } => Some(Self::Sphere(radius)),
            // A spindle or horn torus has chart poles inside its tube.
            SurfaceGeometry::Torus {
                major_radius,
                minor_radius,
                ..
            } if major_radius > minor_radius => Some(Self::Torus(
                minor_radius * major_radius,
                minor_radius * minor_radius,
            )),
            _ => None,
        }
    }

    fn at(self, v: f64) -> f64 {
        match self {
            Self::Cylinder(r) => r * v,
            Self::Cone(k) => 0.5 * k * v * v,
            Self::Sphere(r) => r * r * (1.0 - v.pcos()),
            Self::Torus(c, s) => c * v + s * v.psin(),
            Self::TorusMoment(big, r) => {
                r * (1.5 * r * big * v
                    + (big * big + r * r) * v.psin()
                    + 0.25 * r * big * (2.0 * v).psin())
            }
        }
    }

    /// `G(v + 2π) − G(v)` on a chart periodic in v. A loop lifted
    /// continuously that winds `n` times around v ends `n` periods up
    /// from its start, and `−∮ G du` then misses `n·step·u₀` (`u₀` its
    /// start): read on the strip `d ≤ v < d + 2π`, a cylinder where
    /// `G du` is a form, the cut row's crossings and the jumps of the
    /// wrapped v cancel to that term. A band around a torus's tube is
    /// bounded by two such loops, `du = 0` along both.
    fn v_period_step(self) -> Option<f64> {
        match self {
            Self::Torus(c, _) => Some(std::f64::consts::TAU * c),
            Self::TorusMoment(big, r) => Some(std::f64::consts::TAU * 1.5 * r * r * big),
            _ => None,
        }
    }

    /// The area modulus: the closed surface's area when its chart has a
    /// second pole, whose row costs that much per period.
    fn modulus(self) -> Option<f64> {
        match self {
            Self::Sphere(r) => Some(4.0 * std::f64::consts::PI * r * r),
            Self::Torus(..) | Self::TorusMoment(..) => self
                .v_period_step()
                .map(|step| std::f64::consts::TAU * step),
            _ => None,
        }
    }
}

/// `du/dt` along `pc`.
fn du_dt(pc: &Pcurve, t: f64) -> f64 {
    pc.tangent_at(t).x
}

/// `∫ f` over `[t0, t1]` (either order), by Gauss–Legendre on each
/// span between `knots` inside the interval, or on uniform panels when
/// there are none.
fn integrate(t0: f64, t1: f64, knots: Option<&[f64]>, f: impl Fn(f64) -> f64) -> f64 {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let mut breaks: Vec<f64> = match knots {
        Some(k) => k.iter().copied().filter(|&k| k > lo && k < hi).collect(),
        None => (1..ANALYTIC_PANELS)
            .map(|i| lo + (hi - lo) * i as f64 / ANALYTIC_PANELS as f64)
            .collect(),
    };
    breaks.push(lo);
    breaks.push(hi);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let sum: f64 = breaks
        .windows(2)
        .map(|w| {
            let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            GL16.iter()
                .flat_map(|&(x, wt)| [(mid - half * x, wt), (mid + half * x, wt)])
                .map(|(t, wt)| wt * half * f(t))
                .sum::<f64>()
        })
        .sum();
    if t1 < t0 { -sum } else { sum }
}

/// `∫ G(v + lift) du` along `pc`.
fn pcurve_integral(pc: &Pcurve, lift: f64, g: &dyn Fn(f64) -> f64) -> f64 {
    let (t0, t1) = pc.parameter_range();
    let knots = pc.as_nurbs().map(|n| n.knots.as_slice());
    integrate(t0, t1, knots, |t| g(pc.point_at(t).y + lift) * du_dt(pc, t))
}

/// `∫ G(v) du` along the edge's 3D curve, traversed as `forward` says,
/// and its u travel: `v` from the surface's inverse of each point,
/// lifted by `lift(f, v)` at the share `f` of the traversal, and
/// `du/ds = C′·S_u / |S_u|²` (the charts are orthogonal; the rate does
/// not depend on the u branch). `None` where the inverse fails or a
/// point sits on the pole.
fn edge_integral(
    surface: &SurfaceGeometry,
    edge: &CurveOnEdge,
    forward: bool,
    g: &dyn Fn(f64) -> f64,
    lift: &dyn Fn(f64, f64) -> f64,
) -> Option<(f64, f64)> {
    let (t0, t1) = if forward {
        (edge.t_start, edge.t_end)
    } else {
        (edge.t_end, edge.t_start)
    };
    let knots = match &edge.geometry {
        CurveGeometry::Nurbs(n) => Some(n.knots.as_slice()),
        _ => None,
    };
    let failed = std::cell::Cell::new(false);
    let rates = |s: f64| -> (f64, f64) {
        let p = edge.geometry.point_at(s);
        let Some((u, v)) = project_point_to_uv_analytic(surface, &p, None) else {
            failed.set(true);
            return (0.0, 0.0);
        };
        let su = surface.partial_u(u, v);
        let len2 = su.dot(&su);
        if len2 <= 0.0 {
            failed.set(true);
            return (0.0, 0.0);
        }
        let v = lift((s - t0) / (t1 - t0), v);
        (v, edge.geometry.derivative_at(s, 1).dot(&su) / len2)
    };
    let value = integrate(t0, t1, knots, |s| {
        let (v, du) = rates(s);
        g(v) * du
    });
    let travel = integrate(t0, t1, knots, |s| rates(s).1);
    (!failed.get()).then_some((value, travel))
}

/// Samples per representation when scoring a trim against the surfaces:
/// a prime count at half-step offsets, so they fall between the
/// vertices of a uniform polyline pcurve (a plane-cut sphere's hole
/// pcurve is a 1024-chord polyline; samples on its vertices scored it
/// 4e-13 where its chords sag 1e-7).
const MISFIT_SAMPLES: usize = 17;
/// Largest disagreement (radians) between an edge's u travel on its 3D
/// curve and on its pcurve for the curve to integrate the edge: a
/// pcurve over a pole runs the pole row inside the edge, which the 3D
/// curve cannot see (half a period).
const TRAVEL_AGREEMENT: f64 = 1e-6;

/// How far `pc`'s image and `edge` sit off the true trim, the
/// intersection of the face's surface `own` with the neighbour's
/// `other`: the pcurve's image lies on `own`, so it scores its distance
/// to `other`; the 3D curve scores its distance to either. `None` when
/// `other` has no implicit form.
fn misfits(
    pc: &Pcurve,
    edge: &CurveOnEdge,
    own: &SurfaceGeometry,
    other: &SurfaceGeometry,
) -> Option<(f64, f64)> {
    let off = |s: &SurfaceGeometry, p: &Point3| analytic_signed_distance(s, p).map(f64::abs);
    let (t0, t1) = pc.parameter_range();
    let mut on_pcurve: f64 = 0.0;
    let mut on_curve: f64 = 0.0;
    for k in 0..MISFIT_SAMPLES {
        let f = (k as f64 + 0.5) / MISFIT_SAMPLES as f64;
        let q = pc.point_at(t0 + (t1 - t0) * f);
        on_pcurve = on_pcurve.max(off(other, &own.point_at(q.x, q.y))?);
        let p = edge
            .geometry
            .point_at(edge.t_start + (edge.t_end - edge.t_start) * f);
        on_curve = on_curve.max(off(other, &p)?).max(off(own, &p)?);
    }
    Some((on_pcurve, on_curve))
}

/// Whether the chart point `q` lies on a pole or apex of `surface`, asked
/// of the chart service in space: its image within the linear tolerance
/// of a singular row's point.
fn at_singular_point(surface: &SurfaceGeometry, descriptor: &ChartDescriptor, q: Point3) -> bool {
    singular_point_near(descriptor, &surface.point_at(q.x, q.y), descriptor.linear).is_some()
}

/// The face's area by its boundary integral, or `None` when its surface
/// has no v-only area element (plane, NURBS) or a half-edge has no
/// pcurve.
pub(crate) fn boundary_integral_area(brep: &BRep, face: FaceHandle) -> Option<f64> {
    let surface = brep.faces.get(face)?.surface.as_ref()?;
    let antiderivative = Antiderivative::of(&surface.geometry)?;
    let signed = signed_integral(brep, face, antiderivative)?;
    let area = match antiderivative.modulus() {
        Some(m) => (signed - m * whole_surfaces(signed, m, || bounded_by_seams(brep, face))).abs(),
        None => signed.abs(),
    };
    area.is_finite().then_some(area)
}

/// How many whole closed surfaces of area `m` the signed integral
/// `signed` holds past the face's area, which lies in `(0, m]`. Loops that
/// enclose no area to the integral's rounding bound the whole surface where
/// they are its seams (`seams_only`) and next to nothing where they are not:
/// a ring's face a micron across, left beside a touch, read as the whole
/// ring and put 3.8 on a body's volume of 3.7 (PT-V 518).
fn whole_surfaces(signed: f64, m: f64, seams_only: impl FnOnce() -> bool) -> f64 {
    let nearest = (signed / m).round();
    if (signed - nearest * m).abs() >= 1e-12 * m {
        (signed / m).floor()
    } else if seams_only() {
        nearest - 1.0
    } else {
        nearest
    }
}

/// Whether every edge of `face` lies between it and itself: the face runs
/// along it as often one way as the other. Its own fins are counted, not
/// their mates: a ball glued to a ring it rests in shares the edge of the
/// contact with it, and the mate there is the ring's (corpus TS-K 14244).
fn bounded_by_seams(brep: &BRep, face: FaceHandle) -> bool {
    let mut uses = popkern_math::hash::FastHashMap::default();
    for h in brep.half_edges.values() {
        if brep.loops.get(h.loop_).is_some_and(|l| l.face == face) {
            *uses.entry(h.edge).or_insert(0_usize) += 1;
        }
    }
    uses.values().all(|n| n % 2 == 0)
}

/// `∬ (p − c) · ν dA` over a sphere, cylinder, cone or torus face, less
/// the part the face's vector area states: `ν` the normal away from the
/// axis (from the tube's core circle), `c` the centre, the axis's origin
/// or the apex, and only the offset along `ν` counted. A sphere and a
/// cylinder give their radius times the area, a cone nothing, a torus
/// `∬ (r + R·cos v) dA`. `None` as [`boundary_integral_area`].
pub(crate) fn radial_moment(brep: &BRep, face: FaceHandle) -> Option<f64> {
    let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
    match *surface {
        SurfaceGeometry::Sphere { radius, .. } | SurfaceGeometry::Cylinder { radius, .. } => {
            Some(radius * crate::face::face_area(brep, face).ok()?)
        }
        SurfaceGeometry::Cone { .. } => Some(0.0),
        SurfaceGeometry::Torus {
            major_radius,
            minor_radius,
            ..
        } => {
            // The moment's density changes sign inside the ring: which
            // whole tori it holds is the area's to say.
            let area = Antiderivative::of(surface)?;
            let moment = Antiderivative::TorusMoment(major_radius, minor_radius);
            let extra = whole_surfaces(signed_integral(brep, face, area)?, area.modulus()?, || {
                bounded_by_seams(brep, face)
            });
            let value = signed_integral(brep, face, moment)? - extra * moment.modulus()?;
            value.is_finite().then_some(value)
        }
        _ => None,
    }
}

/// `−∮ G(v) du` over the face's loops with the sign of its winding flag:
/// `∬ g(v) du dv` over the face, modulo the closed surface's.
fn signed_integral(brep: &BRep, face: FaceHandle, antiderivative: Antiderivative) -> Option<f64> {
    let f = brep.faces.get(face)?;
    let surface = f.surface.as_ref()?;
    let g = |v: f64| antiderivative.at(v);
    // The chart's periods and lifts, from the chart service.
    let descriptor = ChartDescriptor::of(&surface.geometry, &Tolerance::default());
    descriptor.u?;
    let v_period = descriptor.v.map(|c| c.period);
    // A u difference brought to its branch nearest zero.
    let wrap = |d: f64| aligned(&descriptor, (d, 0.0), (0.0, 0.0)).0;
    // The whole periods that bring `v` nearest `near`, on a v-periodic chart.
    let v_lift = |v: f64, near: f64| shift_toward(&descriptor, (0.0, v), (0.0, near)).1;
    let mut total = 0.0;
    for l in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
        let start = brep.loops.get(l)?.half_edge;
        let mut uses = Vec::new();
        let mut h = start;
        for _ in 0..=brep.half_edges.len() {
            let he = brep.half_edges.get(h)?;
            let pc = brep.face_use_pcurve(face, h).or(he.pcurve.as_ref())?;
            uses.push((h, he, pc));
            h = he.next;
            if h == start {
                break;
            }
        }
        // Each pcurve lifted in v to resume where the last one ended.
        let (loop_start, mut lift, mut end_v) = {
            let first = uses.first()?.2;
            let p = first.point_at(first.parameter_range().0);
            (p, 0.0, p.y)
        };
        for (k, &(h, he, pc)) in uses.iter().enumerate() {
            let (t0, t1) = pc.parameter_range();
            if k > 0 {
                let v0 = pc.point_at(t0).y;
                lift = v_lift(v0, end_v);
            }
            // The pcurve, unless the 3D curve sits nearer the true trim.
            let on_curve = brep.edges.get(he.edge).and_then(|e| {
                let curve = e.curve.as_ref()?;
                let other = he
                    .mate()
                    .and_then(|m| brep.half_edges.get(m))
                    .and_then(|t| brep.loops.get(t.loop_))
                    .and_then(|tl| brep.faces.get(tl.face))
                    .and_then(|tf| tf.surface.as_ref())?;
                let (pcurve_off, curve_off) =
                    misfits(pc, curve, &surface.geometry, &other.geometry)?;
                if curve_off >= pcurve_off {
                    return None;
                }
                // The sense is the vertices', not the edge's owner: a
                // drilled sphere's split hole arcs ran their curves
                // backwards from their owning half-edge (PK-937).
                let forward = brep.fin_along(h, curve)?.known()?;
                let near = |f: f64, v: f64| v + v_lift(v, pc.point_at(t0 + (t1 - t0) * f).y + lift);
                let (value, travel) = edge_integral(&surface.geometry, curve, forward, &g, &near)?;
                let (start, end) = (pc.point_at(t0), pc.point_at(t1));
                let pcurve_travel = end.x - start.x;
                // The next gap runs from the pcurve's end: the curve's
                // own end is `pcurve_travel − travel` short of it. Run
                // along the row at the start instead when the edge
                // leaves a pole: the curve leaves it at its limit
                // longitude, not the pcurve's, and a row at the pole
                // bounds no area, where one at the end does (Viviani's
                // cap with the ball's poles on its rim read 1.9e-5
                // short, its pole ends' longitude 4e-7 off, PK-1169).
                let at = if at_singular_point(&surface.geometry, &descriptor, start)
                    && !at_singular_point(&surface.geometry, &descriptor, end)
                {
                    start
                } else {
                    end
                };
                let closure = g(at.y + lift) * (pcurve_travel - travel);
                ((travel - pcurve_travel).abs() < TRAVEL_AGREEMENT).then_some(value + closure)
            });
            total -= on_curve.unwrap_or_else(|| pcurve_integral(pc, lift, &g));
            // The iso-row from this pcurve's end to the next one's start.
            let next = uses[(k + 1) % uses.len()].2;
            let end = pc.point_at(t1);
            end_v = end.y + lift;
            let resume = next.point_at(next.parameter_range().0);
            total -= g(end_v) * wrap(resume.x - end.x);
        }
        if let (Some(step), Some(p)) = (antiderivative.v_period_step(), v_period) {
            let windings = ((end_v - loop_start.y) / p).round();
            total += step * windings * loop_start.x;
        }
    }
    // The kernel flag: loops run counter-clockwise in the chart when
    // set, so the integral is the area's own sign.
    Some(if surface.orientation { total } else { -total })
}

#[cfg(test)]
#[path = "face_green_tests.rs"]
mod tests;
