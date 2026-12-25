//! Boundary-ring UV conditioning for the Delaunay incircle test
//! (extracted from `boundary_first.rs` under the structural line
//! budget): collinear-run outward nudge and deterministic cocircular
//! micro-jitter. Both perturb UV only — 3D positions stay canonical,
//! so shared-edge closure is unaffected — and only for the
//! triangulation: the served vertices take back their exact UV
//! (`restore_exact_uv`).
//!
//! Every step is a fraction of the ring along its own axis
//! (`axis_steps`): a chart's axes may differ in kind (a cylinder's are an
//! angle and a length), and interior rows are built between the
//! conditioned rims, so a step taken from the other axis is a length of
//! the mesher's own.

use super::BoundaryRing;
use popkern_math::PortableMath;

/// The conditioning's step, as a fraction of a ring's longest segment.
const CONDITIONING: f64 = 1.0e-7;

/// The most a point is moved, as a fraction of its shorter segment: a
/// parabola's vertex 1e-8 round, sampled nanometres apart on a face 3
/// across, was moved 3e-7 a point and its ring crossed itself nine times
/// (a box over a cone's generator by 2e-8, meshed on a grid; PK-1428).
const OF_OWN_SPACING: f64 = 1.0e-3;

/// How far each point of `ring` may be moved, along axes of unit `step`.
fn reaches(ring: &BoundaryRing, step: (f64, f64)) -> Vec<f64> {
    let n = ring.uv.len();
    let segment = |i: usize| {
        let (a, b) = (ring.uv[i], ring.uv[(i + 1) % n]);
        ((b.0 - a.0) / step.0).phypot((b.1 - a.1) / step.1)
    };
    let lengths: Vec<f64> = (0..n).map(segment).collect();
    // A segment of no length (a pinch's copies) bounds nothing.
    let bound = |l: f64| if l > 0.0 { l } else { f64::INFINITY };
    (0..n)
        .map(|i| {
            let shorter = bound(lengths[i]).min(bound(lengths[(i + n - 1) % n]));
            CONDITIONING.min(OF_OWN_SPACING * shorter)
        })
        .collect()
}

/// The longest segment of `rings` along each axis of the chart. Rings
/// with no extent along an axis take the other's.
fn axis_steps(rings: &[BoundaryRing]) -> (f64, f64) {
    let mut step = (0.0_f64, 0.0_f64);
    for ring in rings {
        let n = ring.uv.len();
        for i in 0..n {
            let (a, b) = (ring.uv[i], ring.uv[(i + 1) % n]);
            step.0 = step.0.max((a.0 - b.0).abs());
            step.1 = step.1.max((a.1 - b.1).abs());
        }
    }
    let longest = step.0.max(step.1);
    let own = |s: f64| match (s > 0.0, longest > 0.0) {
        (true, _) => s,
        (false, true) => longest,
        (false, false) => 1.0,
    };
    (own(step.0), own(step.1))
}

/// Nudge strictly-collinear boundary points OUTWARD by an invisible
/// epsilon in UV. Collinear boundary runs (straight edges sampled at
/// several stations) sit exactly on one line in UV; Bowyer–Watson
/// then connects the run's endpoints directly and the interior
/// stations never join the hull — the coverage check would reject
/// the whole face. Bowed out, every station is on the hull.
fn nudge_collinear_runs(rings: &mut [BoundaryRing]) {
    for ring in rings.iter_mut() {
        let n = ring.uv.len();
        if n < 3 {
            continue;
        }
        let step = axis_steps(std::slice::from_ref(ring));
        let reach = reaches(ring, step);
        let orig: Vec<(f64, f64)> = ring
            .uv
            .iter()
            .map(|p| (p.0 / step.0, p.1 / step.1))
            .collect();
        let mut area2 = 0.0;
        for i in 0..n {
            let (x1, y1) = orig[i];
            let (x2, y2) = orig[(i + 1) % n];
            area2 += x1 * y2 - x2 * y1;
        }
        let turn = if area2 > 0.0 { 1.0 } else { -1.0 };
        for i in 0..n {
            let eps = reach[i];
            let p = orig[i];
            let q = orig[(i + n - 1) % n];
            let r = orig[(i + 1) % n];
            let cross = (p.0 - q.0) * (r.1 - q.1) - (p.1 - q.1) * (r.0 - q.0);
            let span = ((r.0 - q.0).powi(2) + (r.1 - q.1).powi(2))
                .sqrt()
                .max(1e-300);
            if (cross / span).abs() < eps {
                // The right normal of q→r is outward for CCW rings.
                let (dx, dy) = ((r.0 - q.0) / span, (r.1 - q.1) / span);
                ring.uv[i].0 += dy * eps * turn * step.0;
                ring.uv[i].1 -= dx * eps * turn * step.1;
            }
        }
    }
}

/// Deterministic micro-jitter on every boundary point's UV (≈1e-7 of
/// the ring scale, less where its own segments are short; direction hashed from the index): exact COCIRCULAR
/// point groups — font-glyph arcs flatten into them by construction —
/// read as degenerate to the incircle test the same way
/// exactly-collinear runs do, and cascade coverage holes through the
/// Delaunay. The jitter is orders of magnitude below any chord
/// tolerance.
fn jitter_cocircular(rings: &mut [BoundaryRing]) {
    let step = axis_steps(rings);
    let mut k = 0u64;
    for ring in rings.iter_mut() {
        let reach = reaches(ring, step);
        for (uv, reach) in ring.uv.iter_mut().zip(reach) {
            // Cheap deterministic hash → angle.
            k = k
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let angle = (k >> 11) as f64 / (1u64 << 53) as f64 * std::f64::consts::TAU;
            uv.0 += reach * step.0 * angle.pcos();
            uv.1 += reach * step.1 * angle.psin();
        }
    }
}

/// Condition the rings for the incircle test (collinear nudge,
/// cocircular jitter, pinch copies re-snapped together), returning
/// their UV from before, in point order (the order the face's point
/// set lists them) — for [`restore_exact_uv`].
pub(super) fn condition_for_incircle(rings: &mut [BoundaryRing]) -> Vec<(f64, f64)> {
    let shared = shared_points(rings);
    let exact = rings.iter().flat_map(|r| r.uv.iter().copied()).collect();
    nudge_collinear_runs(rings);
    jitter_cocircular(rings);
    resnap_shared_points(rings, &shared);
    exact
}

/// Give the boundary points (the point set's first `exact.len()`) back
/// their unconditioned UV once the triangulation no longer needs the
/// conditioning (PK-877). The nudge and the jitter move a boundary UV
/// off its trim by up to 1e-7 of the ring scale while its 3-D position
/// stays on the trim, and every consumer of the served mesh's UV read
/// that offset as geometry: the exact-surface volume quadrature
/// integrated the (u, v) triangles of a drilled dome's sphere zone
/// 1.3e-8 rad off its exact latitude rim, 1.1e-8 of volume (the face's
/// slivers measured chord-to-trim, not the conditioning).
pub(super) fn restore_exact_uv(uv_pts: &mut [(f64, f64)], exact: &[(f64, f64)]) {
    for (uv, &e) in uv_pts.iter_mut().zip(exact) {
        *uv = e;
    }
}

/// Ring points that coincide exactly — a pinch, where a lobe cut from a
/// ring (`dissolve_pinches`) shares its point with the ring it left —
/// as `(ring, index)` groups, recorded before the conditioning passes.
fn shared_points(rings: &[BoundaryRing]) -> Vec<Vec<(usize, usize)>> {
    let mut by_point: std::collections::BTreeMap<(u64, u64), Vec<(usize, usize)>> =
        std::collections::BTreeMap::new();
    for (r, ring) in rings.iter().enumerate() {
        for (i, uv) in ring.uv.iter().enumerate() {
            by_point
                .entry((uv.0.to_bits(), uv.1.to_bits()))
                .or_default()
                .push((r, i));
        }
    }
    by_point.into_values().filter(|g| g.len() > 1).collect()
}

/// Give every group of [`shared_points`] its first member's conditioned
/// position: the nudge and the jitter move each ring point on its own,
/// and two copies of a pinch moved apart let the lobes' first segments
/// cross, which no constrained triangulation can recover (measured,
/// PK-732: the equal-radius tee's main wall, the copies 3.6e-6 rad
/// apart at the singular point; the wall fell back to a mesh off the
/// canonical edge samples, 893 open mesh edges).
fn resnap_shared_points(rings: &mut [BoundaryRing], groups: &[Vec<(usize, usize)>]) {
    for group in groups {
        let (r0, i0) = group[0];
        let uv = rings[r0].uv[i0];
        for &(r, i) in &group[1..] {
            rings[r].uv[i] = uv;
        }
    }
}

#[cfg(test)]
#[path = "boundary_first_ring_condition_tests.rs"]
mod tests;
