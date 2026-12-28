//! Seed-consumption test for the surface–surface marching driver:
//! distance from a candidate seed to the curves already traced.

use crate::geometry::intersection::contact_classify::relative_bending;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::marching::marching_span::{CubicArc, heading};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// A trace registered for seed consumption, as the cubic arcs a march lays
/// between its samples (`marching_span`): between samples steps apart the
/// curve bulges far past the consumption radius off their chord.
///
/// A CLOSED march claims the whole loop, the arc from its last sample back
/// to its first included: the closing arc is tested with that gap as its
/// radius, the tolerance class the closure decision itself asserted (a
/// rotated torus's lens tip seed 1.1e-4 off a 6.3e-4 closing chord
/// re-marched the loop, and the duplicate records stranded the boolean's
/// assembly, PK-484).
pub(super) struct ConsumedTrace {
    arcs: Vec<CubicArc>,
    /// The closing arc of a closed march and its length, left unwalked.
    closing: Option<(CubicArc, f64)>,
    /// Boxes of each run of [`CHUNK`] arcs (PK-1302: every seed scanned
    /// every segment of every trace, a third of a slow scene's boolean),
    /// each grown by its arcs' bulge; a point outside a box padded by the
    /// radius is farther than it from all of the run's arcs.
    chunks: Vec<(Point3, Point3)>,
}

/// Arcs per box of a trace's chunk index.
const CHUNK: usize = 16;

/// The boxes of the runs of [`CHUNK`] arcs of `arcs`.
fn chunk_boxes(arcs: &[CubicArc]) -> Vec<(Point3, Point3)> {
    arcs.chunks(CHUNK)
        .map(|run| {
            let mut lo = run[0].ends.0;
            let mut hi = lo;
            for arc in run {
                let pad = arc.bulge();
                for q in [arc.ends.0, arc.ends.1] {
                    lo = Point3::new(
                        lo.x.min(q.x - pad),
                        lo.y.min(q.y - pad),
                        lo.z.min(q.z - pad),
                    );
                    hi = Point3::new(
                        hi.x.max(q.x + pad),
                        hi.y.max(q.y + pad),
                        hi.z.max(q.z + pad),
                    );
                }
            }
            (lo, hi)
        })
        .collect()
}

/// Whether `p` lies farther than `radius` outside the box `(lo, hi)`
/// along some axis.
fn outside_box(p: &Point3, (lo, hi): &(Point3, Point3), radius: f64) -> bool {
    p.x < lo.x - radius
        || p.x > hi.x + radius
        || p.y < lo.y - radius
        || p.y > hi.y + radius
        || p.z < lo.z - radius
        || p.z > hi.z + radius
}

/// The straight arc from `a` to `b`.
fn straight(a: Point3, b: Point3) -> CubicArc {
    CubicArc {
        ends: (a, b),
        speeds: (b - a, b - a),
    }
}

impl ConsumedTrace {
    /// The trace through `samples` on the curve of `surfaces`, `closed`
    /// where its march said so.
    pub(super) fn through(
        surfaces: (&SurfaceGeometry, &SurfaceGeometry),
        samples: &[MarchSample],
        closed: bool,
        tolerance: &Tolerance,
    ) -> Self {
        // In a touch's zone the two normals are parallel to within what the
        // place is known to, and the heading read off them is any.
        let along: Vec<Option<Vec3>> = samples
            .iter()
            .map(|s| {
                let told = Band::at(surfaces, s, tolerance).is_none_or(|b| b.crosses());
                heading(surfaces, s, 1.0).filter(|_| told).map(|h| h.along)
            })
            .collect();
        let mut arcs: Vec<CubicArc> = (1..samples.len())
            .map(|k| {
                let mut arc = straight(samples[k - 1].point, samples[k].point);
                let chord = arc.speeds.0;
                let length = chord.length();
                // The direction there, turned the way the trace runs; the
                // chord's where a corner turns. At one end alone it says
                // what the other's is, the arc bending evenly.
                let speed = |d: Option<Vec3>| {
                    let d = d?;
                    let forward = d.dot(&chord);
                    (forward.abs() > 0.8 * length).then(|| d * length.copysign(forward))
                };
                arc.speeds = match (speed(along[k - 1]), speed(along[k])) {
                    (Some(a), Some(b)) => (a, b),
                    (Some(a), None) => (a, chord * 2.0 - a),
                    (None, Some(b)) => (chord * 2.0 - b, b),
                    (None, None) => (chord, chord),
                };
                arc
            })
            .collect();
        let (first, last) = (samples.first(), samples.last());
        let closing = first
            .zip(last)
            .filter(|_| closed)
            .map(|(a, b)| (straight(b.point, a.point), a.point.distance_to(&b.point)));
        if let ([one], true) = (samples, arcs.is_empty()) {
            arcs.push(straight(one.point, one.point));
        }
        Self {
            chunks: chunk_boxes(&arcs),
            arcs,
            closing,
        }
    }

    fn passes(&self, p: &Point3, radius: f64) -> bool {
        let near = |arc: &CubicArc| arc.distance_to(p) < radius;
        let runs = self.chunks.iter().zip(self.arcs.chunks(CHUNK));
        for (bounds, run) in runs {
            if !outside_box(p, bounds, radius) && run.iter().any(near) {
                return true;
            }
        }
        self.closing
            .as_ref()
            .is_some_and(|(arc, gap)| arc.distance_to(p) < radius.max(*gap))
    }
}

/// Whether `p` lies within `radius` of any trace: of the curve laid through
/// it, not of its samples, which stand steps apart.
pub(super) fn point_near_traces(p: &Point3, traces: &[ConsumedTrace], radius: f64) -> bool {
    traces.iter().any(|trace| trace.passes(p, radius))
}

/// Registers `trace`, marched from `seed`, and the seed itself where the
/// trace passes it by farther than `radius`: a seed marched is done with.
/// The queue ends only by that. Where a march drops its own start (a step
/// past the crossing it ends in), two crossings 1.3e-4 apart sent each
/// other's departures back for ever (CB-V 8310).
pub(super) fn consume_march(
    consumed: &mut Vec<ConsumedTrace>,
    seed: &MarchSample,
    trace: ConsumedTrace,
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    (radius, tolerance): (f64, &Tolerance),
) {
    let held = trace.passes(&seed.point, radius);
    consumed.push(trace);
    if !held {
        let seed = std::slice::from_ref(seed);
        consumed.push(ConsumedTrace::through(surfaces, seed, false, tolerance));
    }
}

/// The normals' sine under which a seed's band stops widening where the
/// surfaces' bending can't be read: within a thousandth of tangent.
const BAND_SINE_FLOOR: f64 = 1e-3;

/// How near a traced polyline `seed` must lie to be on it: `base`
/// (ten tolerances), widened to the tolerance band about the curve where
/// the surfaces meet at a shallow angle, `tol / sin θ` with `θ` the angle
/// between their normals at the seed. Across that band the surfaces lie
/// within the tolerance of each other, so a march converges anywhere in
/// it: a cylinder and a cone crossing at their tangency re-traced one
/// branch half eight times, each copy up to 7e-4 from the others where
/// its sine stayed near 1e-3 (W3c, V cells). The traced polyline and the
/// seed each lie anywhere across the band, so the reach is its full
/// width, twice the half-width: a plane along a frustum's ruling re-traced
/// its thin loop seven times, each seed converged just past the half-width
/// from the polylines before it (6.39e-5 against 6.35e-5).
///
/// Toward a touch the band widens until it is as wide as the touch's own
/// zone, where surfaces bending apart as these do stand within the
/// tolerance: no farther. Held to a sine of a thousandth instead, a seed
/// twice the zone out from a crossing stood off the loop it lay on, and the
/// loop was followed twice (PR-V 11103).
pub(super) fn consumed_reach(
    base: f64,
    (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
    seed: &MarchSample,
    tolerance: &Tolerance,
) -> f64 {
    let Some(band) = Band::at((s1, s2), seed, tolerance) else {
        return base;
    };
    let held = 2.0 * tolerance.linear() / BAND_SINE_FLOOR;
    base.max(band.wide.min(band.zone.map_or(held, |z| z.max(held))))
}

/// The band about a curve in which two surfaces stand within the tolerance
/// of each other.
struct Band {
    /// Its width at a place, by the angle the surfaces cross at there.
    wide: f64,
    /// The width of a touch's zone between surfaces bending apart as they do
    /// there; none where the bending can't be read.
    zone: Option<f64>,
}

impl Band {
    /// The band at `at`; `None` where a surface has no normal.
    fn at(
        (s1, s2): (&SurfaceGeometry, &SurfaceGeometry),
        at: &MarchSample,
        tolerance: &Tolerance,
    ) -> Option<Self> {
        let n1 = s1.normal_at(at.u1, at.v1).normalized()?;
        let n2 = s2.normal_at(at.u2, at.v2).normalized()?;
        let both = 2.0 * tolerance.linear();
        let bending = relative_bending((s1, (at.u1, at.v1)), (s2, (at.u2, at.v2)))
            .map(|[a, b]| a.abs().max(b.abs()));
        Some(Self {
            wide: both / n1.cross(&n2).length(),
            zone: bending.map(|b| (2.0 * both / b).sqrt()),
        })
    }

    /// Whether the surfaces cross there, for all the place is known: it
    /// stands outside every touch's zone.
    fn crosses(&self) -> bool {
        self.zone.is_none_or(|zone| self.wide < zone)
    }
}

#[cfg(test)]
#[path = "surface_surface_consumed_tests.rs"]
mod tests;
