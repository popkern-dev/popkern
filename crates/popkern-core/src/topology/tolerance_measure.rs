//! The one measure of an edge's inconsistency with its neighbours
//! (tolerant modelling contract, item 6).
//!
//! A tolerant edge's tolerance states how far its stored geometry may
//! disagree with itself: its 3-D curve against each fin's image (the
//! fin's pcurve mapped through its face's surface), and its ends
//! against its vertices. This module measures both, one way, for every
//! consumer: the tolerance policy settling stamps, validation, and the
//! census that audits stamps against geometry.
//!
//! - **Fin deviation**: the larger of the two one-sided distances
//!   between the curve and the fin image as point sets, so no
//!   same-parameter assumption is made. A screen reads the distance at
//!   matched fractions first: any pairing of the two curves puts every
//!   point at least as far from its partner as from its nearest point on
//!   the other curve, so the matched-fraction distance bounds both
//!   one-sided distances from above at its stations. Only a fin whose
//!   screen passes the linear reach is projected (the true point-set
//!   distance, curve onto image and image onto curve). Each projected
//!   station maximum is refined by golden section on values over its
//!   two neighbouring stations: the value at a flat maximum is
//!   accurate to second order in the located parameter, so values
//!   suffice for a maximum's height (unlike a minimum's place). A fin
//!   whose trace runs against its half-edge keeps the matched-fraction
//!   reading (a reversed pcurve must not be excused).
//! - **End gap**: at each end of a fin, the larger of the curve end's
//!   and the image end's distance to the vertex there.
//!
//! The measure is sampled and refined, not certified: a peak narrower
//! than a station can be missed. Certified stamps are deferred
//! (tolerant-modeling-foundations §2); the census audits this measure
//! against a denser reference.

use super::brep::BRep;
use crate::geometry::Point3;
use crate::geometry::curve::{CurveEval, CurveOnEdge};
use crate::geometry::curve_nearest_param::nearest_param_on_curve;
use crate::geometry::pcurve::Pcurve;
use crate::geometry::pcurve_trace::nearest_on_trace;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::topology::{EdgeHandle, HalfEdgeHandle};

/// Stations per fin (plus both ends).
pub const FIN_STATIONS: usize = 64;

/// Coarse samples for each projection onto the fin image.
const TRACE_SAMPLES: usize = 64;

/// Golden-section iterations refining a station maximum: the bracket
/// is two stations wide and shrinks by 0.618 per step, to ~1e-10 of a
/// station after 48.
const REFINE_ITERATIONS: usize = 48;

/// How many of the largest station values are refined (a fin's
/// deviation may have several local maxima of similar height).
const REFINED_PEAKS: usize = 3;

/// One fin's measured disagreement with its edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FinMeasure {
    /// The fin (half-edge) measured.
    pub half_edge: HalfEdgeHandle,
    /// The larger one-sided point-set distance between the edge's curve
    /// and the fin image, refined at its peaks (the matched-fraction
    /// screen's value where that stays within the linear reach).
    pub deviation: f64,
    /// Whether the projection pass ran (the screen passed the reach).
    pub projected: bool,
    /// End gap at the fin's origin vertex.
    pub origin_gap: f64,
    /// End gap at the fin's destination vertex.
    pub destination_gap: f64,
}

/// The sampling density of a measurement: production reads
/// [`FIN_STATIONS`]; the census audits against a denser reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MeasureDensity {
    /// Stations per fin.
    pub stations: usize,
    /// Whether the projection pass always runs (the reference), or only
    /// past the linear reach (production).
    pub always_project: bool,
}

impl MeasureDensity {
    /// The production density.
    pub const PRODUCTION: Self = Self {
        stations: FIN_STATIONS,
        always_project: false,
    };

    /// A reference density for audits: `stations` stations, always
    /// projected.
    pub fn reference(stations: usize) -> Self {
        Self {
            stations: stations.max(2),
            always_project: true,
        }
    }
}

impl BRep {
    /// The measured disagreement of fin `heh` with its edge, at
    /// production density. `None` when the fin has no edge curve, no
    /// pcurve or no surface (a fin without a pcurve has no image to
    /// measure; its edge's distance to the surface is read by
    /// [`Self::fin_surface_deviation`]).
    pub fn fin_measure(&self, heh: HalfEdgeHandle) -> Option<FinMeasure> {
        self.fin_measure_at(heh, MeasureDensity::PRODUCTION)
    }

    /// [`Self::fin_measure`] at a chosen density.
    pub fn fin_measure_at(
        &self,
        heh: HalfEdgeHandle,
        density: MeasureDensity,
    ) -> Option<FinMeasure> {
        let he = self.half_edges.get(heh)?;
        let edge = self.edges.get(he.edge)?;
        let curve = edge.curve.as_ref()?;
        let pcurve = he.pcurve.as_ref()?;
        let face = self.faces.get(self.loops.get(he.loop_)?.face)?;
        let surface = &face.surface.as_ref()?.geometry;
        let forward = self.half_edge_runs_forward(heh, curve, edge.half_edge);
        let fin = Fin {
            curve,
            forward,
            pcurve,
            surface,
        };
        let reach = self.tolerance.linear_reach();
        let (screen, origin_gap, destination_gap) = {
            let origin = self.vertices.get(he.origin)?.position;
            let dest_vertex = self.fin_destination(heh)?;
            let destination = self.vertices.get(dest_vertex)?.position;
            let screen = fin.matched_fraction_max(density.stations);
            let (c0, c1) = (fin.curve_point(0.0), fin.curve_point(1.0));
            let (i0, i1) = (fin.image_point(0.0), fin.image_point(1.0));
            (
                screen,
                origin.distance_to(&c0).max(origin.distance_to(&i0)),
                destination
                    .distance_to(&c1)
                    .max(destination.distance_to(&i1)),
            )
        };
        let project = density.always_project || screen > reach;
        let deviation = if project {
            fin.point_set_deviation(density.stations).unwrap_or(screen)
        } else {
            screen
        };
        Some(FinMeasure {
            half_edge: heh,
            deviation,
            projected: project,
            origin_gap,
            destination_gap,
        })
    }

    /// The largest fin deviation of edge `eh` over its fins with images
    /// (0 when none can be measured): the quantity an edge's tolerance
    /// must cover (contract item 2, faces carrying no tolerance).
    pub fn edge_inconsistency(&self, eh: EdgeHandle) -> f64 {
        self.edge_fins(eh)
            .into_iter()
            .filter_map(|h| self.fin_measure(h))
            .map(|m| m.deviation)
            .filter(|d| d.is_finite())
            .fold(0.0, f64::max)
    }

    /// Distance from edge `eh`'s curve to the surface of the face fin
    /// `heh` lies on, at `stations` stations: the reading for a fin
    /// without a pcurve.
    pub fn fin_surface_deviation(&self, heh: HalfEdgeHandle, stations: usize) -> Option<f64> {
        let he = self.half_edges.get(heh)?;
        let curve = self.edges.get(he.edge)?.curve.as_ref()?;
        let face = self.faces.get(self.loops.get(he.loop_)?.face)?;
        let surface = &face.surface.as_ref()?.geometry;
        let n = stations.max(2);
        let mut worst = 0.0_f64;
        for i in 0..=n {
            let t = curve.t_start + (curve.t_end - curve.t_start) * (i as f64 / n as f64);
            let p = curve.geometry.point_at(t);
            let (u, v) = surface.closest_point(&p)?;
            worst = worst.max(surface.point_at(u, v).distance_to(&p));
        }
        Some(worst)
    }

    /// The fins of edge `eh`: every half-edge of its radial ring (both
    /// uses of a manifold edge, one of a free edge, all of a
    /// non-manifold ring).
    pub fn edge_fins(&self, eh: EdgeHandle) -> Vec<HalfEdgeHandle> {
        match self.edges.get(eh) {
            Some(edge) if self.half_edges.contains_key(edge.half_edge) => {
                super::brep_edge_surface_compatibility_helpers::unique_edge_half_edges(
                    self,
                    edge.half_edge,
                )
            }
            _ => Vec::new(),
        }
    }
}

/// A fin's two curves, both read by fraction along the half-edge.
struct Fin<'a> {
    curve: &'a CurveOnEdge,
    forward: bool,
    pcurve: &'a Pcurve,
    surface: &'a SurfaceGeometry,
}

impl Fin<'_> {
    fn curve_param(&self, frac: f64) -> f64 {
        let (a, b) = if self.forward {
            (self.curve.t_start, self.curve.t_end)
        } else {
            (self.curve.t_end, self.curve.t_start)
        };
        a + (b - a) * frac
    }

    fn curve_point(&self, frac: f64) -> Point3 {
        self.curve.geometry.point_at(self.curve_param(frac))
    }

    fn image_param(&self, frac: f64) -> f64 {
        let (a, b) = self.pcurve.parameter_range();
        a + (b - a) * frac
    }

    fn image_point(&self, frac: f64) -> Point3 {
        let uv = self.pcurve.point_at(self.image_param(frac));
        self.surface.point_at(uv.x, uv.y)
    }

    /// The matched-fraction distance's maximum over the stations.
    fn matched_fraction_max(&self, stations: usize) -> f64 {
        let n = stations.max(2);
        (0..=n)
            .map(|i| {
                let f = i as f64 / n as f64;
                self.curve_point(f).distance_to(&self.image_point(f))
            })
            .fold(0.0, f64::max)
    }

    /// Curve onto image: distance from the curve at `frac` to the image.
    fn curve_to_image(&self, frac: f64) -> f64 {
        nearest_on_trace(
            self.pcurve,
            self.surface,
            &self.curve_point(frac),
            TRACE_SAMPLES,
        )
        .distance
    }

    /// Image onto curve: distance from the image at `frac` to the curve.
    /// On a closed curve both ends are one point, and the shared
    /// nearest-parameter search refines only the first bracket at a
    /// tie: a point just before the closure read the far end's
    /// bracket (a cylinder rim's image 0.045 off its own circle). The
    /// bracket inside each end is searched too.
    fn image_to_curve(&self, frac: f64) -> f64 {
        let p = self.image_point(frac);
        let mut d = nearest_param_on_curve(self.curve, &p).1;
        let (lo, hi) = (
            self.curve.t_start.min(self.curve.t_end),
            self.curve.t_start.max(self.curve.t_end),
        );
        let g = &self.curve.geometry;
        let closure = g.point_at(lo).distance_to(&g.point_at(hi));
        let scale = 1.0 + p.x.abs() + p.y.abs() + p.z.abs();
        if closure <= 1e-9 * scale && hi > lo {
            let step = (hi - lo) / TRACE_SAMPLES as f64;
            let dist = |t: f64| g.point_at(t).distance_to(&p);
            d = d
                .min(golden_min(lo, lo + step, &dist))
                .min(golden_min(hi - step, hi, &dist));
        }
        d
    }

    /// The larger one-sided point-set distance, refined at its peaks;
    /// `None` when the image's trace runs against the half-edge (the
    /// caller keeps the matched-fraction reading).
    fn point_set_deviation(&self, stations: usize) -> Option<f64> {
        let n = stations.max(2);
        let fracs: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        let traces: Vec<_> = fracs
            .iter()
            .map(|&f| {
                nearest_on_trace(
                    self.pcurve,
                    self.surface,
                    &self.curve_point(f),
                    TRACE_SAMPLES,
                )
            })
            .collect();
        if !advances_forward(traces.iter().map(|t| t.t), self.pcurve.parameter_range(), n) {
            return None;
        }
        let a: Vec<f64> = traces.iter().map(|t| t.distance).collect();
        let b: Vec<f64> = fracs.iter().map(|&f| self.image_to_curve(f)).collect();
        let step = 1.0 / n as f64;
        let side_a = refine_peaks(&a, step, &|f| self.curve_to_image(f));
        let side_b = refine_peaks(&b, step, &|f| self.image_to_curve(f));
        Some(side_a.max(side_b))
    }
}

/// The largest value of `g` over `[0, 1]`, from its station values
/// `values` (step `step`), refining the [`REFINED_PEAKS`] largest
/// station maxima by golden section on values over their neighbouring
/// stations. A refinement may only raise the station value; the result
/// is padded by the final bracket's spread.
fn refine_peaks(values: &[f64], step: f64, g: &impl Fn(f64) -> f64) -> f64 {
    let n = values.len();
    let mut best = values
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0, f64::max);
    let mut peaks: Vec<usize> = (0..n)
        .filter(|&i| {
            let v = values[i];
            v.is_finite() && (i == 0 || v >= values[i - 1]) && (i + 1 == n || v >= values[i + 1])
        })
        .collect();
    peaks.sort_by(|&x, &y| values[y].total_cmp(&values[x]));
    for &i in peaks.iter().take(REFINED_PEAKS) {
        let lo = (i as f64 - 1.0).max(0.0) * step;
        let hi = ((i + 1) as f64 * step).min(1.0);
        best = best.max(golden_max(lo, hi, g));
    }
    best
}

/// Golden-section maximisation of `g` over `[lo, hi]`, returning the
/// largest value evaluated plus the final bracket's spread.
fn golden_max(lo: f64, hi: f64, g: &impl Fn(f64) -> f64) -> f64 {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - (b - a) * INV_PHI;
    let mut d = a + (b - a) * INV_PHI;
    let (mut gc, mut gd) = (g(c), g(d));
    let mut best = gc.max(gd);
    for _ in 0..REFINE_ITERATIONS {
        if gc >= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - (b - a) * INV_PHI;
            gc = g(c);
            best = best.max(gc);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + (b - a) * INV_PHI;
            gd = g(d);
            best = best.max(gd);
        }
    }
    if best.is_finite() {
        best + (gc - gd).abs()
    } else {
        0.0
    }
}

/// Golden-section minimisation of `g` over `[lo, hi]`: the smallest
/// value evaluated, ends included.
fn golden_min(lo: f64, hi: f64, g: &impl Fn(f64) -> f64) -> f64 {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - (b - a) * INV_PHI;
    let mut d = a + (b - a) * INV_PHI;
    let (mut gc, mut gd) = (g(c), g(d));
    let mut best = g(lo).min(g(hi)).min(gc).min(gd);
    for _ in 0..REFINE_ITERATIONS {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - (b - a) * INV_PHI;
            gc = g(c);
            best = best.min(gc);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + (b - a) * INV_PHI;
            gd = g(d);
            best = best.min(gd);
        }
    }
    best
}

/// Whether nearest-trace parameters advance along the pcurve's own
/// direction (seam wraps allowed), as the pcurve deviation report
/// reads it.
fn advances_forward(ts: impl Iterator<Item = f64>, range: (f64, f64), samples: usize) -> bool {
    let span = range.1 - range.0;
    let width = span.abs();
    if width <= 0.0 || width.is_nan() {
        return true;
    }
    let slack = width / (4.0 * samples.max(1) as f64);
    let mut previous: Option<f64> = None;
    for t in ts {
        if let Some(p) = previous {
            let delta = (t - p) * span.signum();
            if delta < -slack && delta > -width * 0.5 {
                return false;
            }
        }
        previous = Some(t);
    }
    true
}

#[cfg(test)]
#[path = "tolerance_measure_tests.rs"]
mod tests;
