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
//!   The image's ends must meet the curve's: their distance counts in
//!   full, never excused by projection.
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
use crate::tolerance::Tolerance;
use crate::topology::{EdgeHandle, HalfEdgeHandle};

#[path = "tolerance_measure_search.rs"]
mod search;
use search::{
    advances_forward, golden_min, refine_candidates, refine_peaks, scan_candidates, span_stations,
    station_fractions,
};

/// Stations per fin (plus both ends).
pub const FIN_STATIONS: usize = 64;

/// Coarse samples for each projection onto the fin image.
const TRACE_SAMPLES: usize = 16;

/// Golden-section iterations refining a station maximum: the bracket
/// is two stations wide and shrinks by 0.618 per step, to ~1e-5 of a
/// station after 24 — ample, since a maximum's height is second-order
/// accurate in its place (48 made a thickened sphere-capped rod's
/// measure twice its budget).
const REFINE_ITERATIONS: usize = 24;

/// Stations of the projection pass: a quarter of the screen's at
/// production density (each station projects onto both curves; the
/// refinement of its peaks finds what lies between), every station for a
/// reference audit. A thickened sphere-capped rod's measure doubled its
/// budget at the screen's density. `screen` is the screen's station
/// count: the reference projects at each; production at a quarter of its
/// base density, guided refinement chasing the screen's peaks (a
/// quarter of a dense fit's span stations cost corpus scenes 2-3x).
fn projection_stations(density: MeasureDensity, screen: usize) -> usize {
    if density.always_project {
        screen
    } else {
        (density.stations / 4).max(8)
    }
}

/// The finest spans the trace-direction check reads (the production
/// projection's).
const DIRECTION_SPANS: usize = FIN_STATIONS / 4;

/// How many of the largest station values are refined (a fin's
/// deviation may have several local maxima of similar height).
const REFINED_PEAKS: usize = 2;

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
        let (fin, origin, destination) = self.fin_parts(heh)?;
        // Production refines only past a quarter of the reach (a value
        // under it cannot pass the reach the stamp and the audit read);
        // the reference audit refines every peak.
        let refine_above = if density.always_project {
            0.0
        } else {
            0.25 * Tolerance::default().linear_reach()
        };
        let stations = density.stations.max(span_stations(fin.curve, fin.pcurve));
        let screen = fin.matched_fraction_max(stations, refine_above);
        let (origin_gap, destination_gap) = fin.end_gaps(origin, destination);
        let project = density.always_project || screen > Tolerance::default().linear_reach();
        let deviation = if project {
            fin.point_set_deviation(
                projection_stations(density, stations),
                stations,
                refine_above,
            )
            .unwrap_or(screen)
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

    /// Fin `heh`'s end gaps at its origin and destination vertices, alone
    /// (four evaluations): what a vertex's ball must hold beside the
    /// edge's tube. `None` as [`Self::fin_measure`].
    pub fn fin_end_gaps(&self, heh: HalfEdgeHandle) -> Option<(f64, f64)> {
        let (fin, origin, destination) = self.fin_parts(heh)?;
        Some(fin.end_gaps(origin, destination))
    }

    /// The matched-fraction screen of fin `heh` at production density:
    /// an upper bound of its deviation at the stations, cheap (no
    /// projection).
    pub fn fin_screen(&self, heh: HalfEdgeHandle) -> Option<f64> {
        let (fin, _, _) = self.fin_parts(heh)?;
        let stations = FIN_STATIONS.max(span_stations(fin.curve, fin.pcurve));
        Some(fin.matched_fraction_max(stations, 0.25 * Tolerance::default().linear_reach()))
    }

    /// Edge `eh`'s inconsistency where it may pass `known`: a fin whose
    /// screen stays at or under `known` is read at its screen (the
    /// projection could only lower it), the rest are measured in full.
    /// Equal to [`Self::edge_inconsistency`] whenever that exceeds
    /// `known`; a settle that would keep `known` anyway skips the cost.
    pub fn edge_inconsistency_past(&self, eh: EdgeHandle, known: f64) -> f64 {
        self.edge_fins(eh)
            .into_iter()
            .filter_map(|h| match self.fin_screen(h) {
                Some(screen) if screen <= known => Some(screen),
                Some(_) => self.fin_measure(h).map(|m| m.deviation),
                // No image (no pcurve): the curve's distance to the surface.
                None => self.fin_surface_deviation(h, FIN_STATIONS),
            })
            .filter(|d| d.is_finite())
            .fold(0.0, f64::max)
    }

    /// A fin's curves and its end vertices' positions.
    fn fin_parts(&self, heh: HalfEdgeHandle) -> Option<(Fin<'_>, Point3, Point3)> {
        let he = self.half_edges.get(heh)?;
        let edge = self.edges.get(he.edge)?;
        let curve = edge.curve.as_ref()?;
        let pcurve = he.pcurve.as_ref()?;
        let face = self.faces.get(self.loops.get(he.loop_)?.face)?;
        let surface = &face.surface.as_ref()?.geometry;
        let forward = self.half_edge_runs_forward(heh, curve, edge.half_edge);
        let origin = self.vertices.get(he.origin)?.position;
        let destination = self.vertices.get(self.fin_destination(heh)?)?.position;
        Some((
            Fin {
                curve,
                forward,
                pcurve,
                surface,
            },
            origin,
            destination,
        ))
    }

    /// The largest fin deviation of edge `eh` over its fins with images
    /// (0 when none can be measured): the quantity an edge's tolerance
    /// must cover (contract item 2, faces carrying no tolerance).
    pub fn edge_inconsistency(&self, eh: EdgeHandle) -> f64 {
        self.edge_fins(eh)
            .into_iter()
            .filter_map(|h| {
                self.fin_measure(h)
                    .map(|m| m.deviation)
                    // No image (no pcurve): the curve's distance to the surface.
                    .or_else(|| self.fin_surface_deviation(h, FIN_STATIONS))
            })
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
    ///
    /// Read off the radial ring, in the ring's size: a scan of every
    /// half-edge per edge made settling a body quadratic (a disc's 64th
    /// slot cut 2.7x its first). A ring whose links are stale (a fin
    /// naming another edge, or the edge's own fin missing from it) falls
    /// back to the scan.
    pub fn edge_fins(&self, eh: EdgeHandle) -> Vec<HalfEdgeHandle> {
        let Some(edge) = self.edges.get(eh) else {
            return Vec::new();
        };
        if !self.half_edges.contains_key(edge.half_edge) {
            return Vec::new();
        }
        let ring = self.radial_fins(eh);
        let coherent = ring.contains(&edge.half_edge)
            && ring
                .iter()
                .all(|&h| self.half_edges.get(h).is_some_and(|f| f.edge == eh));
        if coherent {
            ring
        } else {
            super::brep_edge_surface_compatibility_helpers::unique_edge_half_edges(
                self,
                edge.half_edge,
            )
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

    /// The end gaps at `origin` and `destination`: the larger of the
    /// curve end's and the image end's distance there.
    fn end_gaps(&self, origin: Point3, destination: Point3) -> (f64, f64) {
        let (c0, c1) = (self.curve_point(0.0), self.curve_point(1.0));
        let (i0, i1) = (self.image_point(0.0), self.image_point(1.0));
        // The image's ends pair with the fin's vertices whichever way
        // keeps the worse gap smaller: producers store a fin's pcurve
        // either way round (a spindle offset's pole fins read 0.4, the
        // edge's length, against the half-edge's own direction).
        let natural = (origin.distance_to(&i0), destination.distance_to(&i1));
        let swapped = (origin.distance_to(&i1), destination.distance_to(&i0));
        let (g0, g1) = if natural.0.max(natural.1) <= swapped.0.max(swapped.1) {
            natural
        } else {
            swapped
        };
        (
            origin.distance_to(&c0).max(g0),
            destination.distance_to(&c1).max(g1),
        )
    }

    /// The matched-fraction distance's maximum over the stations, its end
    /// brackets and station maxima scanned and the best refined (cheap,
    /// no projection): a peak between two stations read 5.9e-7 at them
    /// and 1.02e-6 at its top. Only a fin past `refine_above` (a quarter
    /// of the reach: the twelfth tap of a housing cost 2.08x the first when
    /// every fin refined) has its maxima scanned, down to a quarter of it
    /// (a spike 1.05e-6 off stood beside a station maximum of 1.5e-7).
    fn matched_fraction_max(&self, stations: usize, refine_above: f64) -> f64 {
        let fracs = station_fractions(stations.max(2));
        let matched = |f: f64| self.curve_point(f).distance_to(&self.image_point(f));
        let values: Vec<f64> = fracs.iter().map(|&f| matched(f)).collect();
        let station_max = values.iter().copied().fold(0.0, f64::max);
        let suspect = station_max > refine_above;
        let scan_above = if suspect { 0.25 } else { 1.0 } * refine_above;
        let candidates = scan_candidates(&values, &fracs, scan_above, &matched);
        station_max.max(refine_candidates(&candidates, refine_above, &matched, None))
    }

    /// Curve onto image: distance from the curve at `frac` to the image.
    /// The matched-fraction partner bounds it: a projection landing in
    /// the wrong basin (a near-tangent record passing its image twice
    /// read 1.27e-3 where the partner lay 2.7e-4 off) never reads above
    /// a point the image is known to hold.
    fn curve_to_image(&self, frac: f64) -> f64 {
        let p = self.curve_point(frac);
        nearest_on_trace(self.pcurve, self.surface, &p, TRACE_SAMPLES)
            .distance
            .min(p.distance_to(&self.image_point(frac)))
    }

    /// Image onto curve: distance from the image at `frac` to the curve.
    /// On a closed curve both ends are one point, and the shared
    /// nearest-parameter search refines only the first bracket at a
    /// tie: a point just before the closure read the far end's
    /// bracket (a cylinder rim's image 0.045 off its own circle). The
    /// bracket inside each end is searched too.
    fn image_to_curve(&self, frac: f64) -> f64 {
        let p = self.image_point(frac);
        let mut d = nearest_param_on_curve(self.curve, &p)
            .1
            .min(p.distance_to(&self.curve_point(frac)));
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
    /// caller keeps the matched-fraction reading). Peaks reading at or
    /// under `refine_above` at their stations are not refined (an exact
    /// offset edge whose parametrization differs from its image's read
    /// 1e-6 matched and 1e-11 projected, and refined every peak: a
    /// thickened sphere-capped rod's measure cost 6x its base).
    fn point_set_deviation(
        &self,
        stations: usize,
        screen_stations: usize,
        refine_above: f64,
    ) -> Option<f64> {
        let n = stations.max(2);
        let fracs = station_fractions(n);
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
        // The direction is read at no finer than the screen's projection
        // spans: the check's slack is a fraction of a span, and at the
        // audit's 1024 stations the nearest-trace search's own jitter read
        // as running backwards (the reference fell back to the matched
        // screen, 9e-4, where the image lay 8e-8 off).
        let every = (n / DIRECTION_SPANS).max(1);
        let ts = traces.iter().step_by(every).map(|t| t.t);
        if !advances_forward(ts, self.pcurve.parameter_range(), n / every) {
            return None;
        }
        let a: Vec<f64> = traces
            .iter()
            .zip(&fracs)
            .map(|(t, &f)| {
                t.distance
                    .min(self.curve_point(f).distance_to(&self.image_point(f)))
            })
            .collect();
        let b: Vec<f64> = fracs.iter().map(|&f| self.image_to_curve(f)).collect();
        // Matched distances guide the refinement and bound what it reads.
        let guide = |f: f64| self.curve_point(f).distance_to(&self.image_point(f));
        let (c2i, i2c) = (|f| self.curve_to_image(f), |f| self.image_to_curve(f));
        let bound = Some(&guide as &dyn Fn(f64) -> f64);
        let mut side_a = refine_peaks(&a, &fracs, refine_above, &c2i, bound);
        let mut side_b = refine_peaks(&b, &fracs, refine_above, &i2c, bound);
        // The projection pass is coarser than the screen: it also refines
        // where the screen's matched distance peaks (a narrow tent between
        // two projection stations, found by the screen, read zero here).
        let fine = station_fractions(screen_stations.max(n));
        let matched: Vec<f64> = fine.iter().map(|&f| guide(f)).collect();
        let candidates = scan_candidates(&matched, &fine, 0.25 * refine_above, &guide);
        side_a = side_a.max(refine_candidates(&candidates, refine_above, &c2i, bound));
        side_b = side_b.max(refine_candidates(&candidates, refine_above, &i2c, bound));
        // The ends are never excused by projection: the image's end must
        // meet the curve's (the pcurve consistency check reads it so; a
        // boolean's carried trims ended 1e-6..9e-6 off their curves' ends,
        // unstamped, once validation read the stamp).
        let ends = self
            .curve_point(0.0)
            .distance_to(&self.image_point(0.0))
            .max(self.curve_point(1.0).distance_to(&self.image_point(1.0)));
        if crate::trace::trace_enabled("tolerance-measure") {
            let screen = self.matched_fraction_max(n, 0.0);
            eprintln!(
                "[tolerance-measure] curve->image {side_a:.3e} image->curve {side_b:.3e} matched {screen:.3e}"
            );
        }
        Some(side_a.max(side_b).max(ends))
    }
}

#[cfg(test)]
#[path = "tolerance_measure_tests.rs"]
mod tests;
