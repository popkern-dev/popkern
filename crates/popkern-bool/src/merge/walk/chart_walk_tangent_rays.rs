//! Order of rays leaving a branch point along one tangent (split from
//! `chart_walk_next.rs` under the 500-line file budget).
//!
//! The wedge matching sorts a branch point's rays by the bearing they
//! leave at. Rays leaving along one tangent (the arms of a tangent
//! crossing, a record tangent to a boundary edge where it ends) tie
//! there to the endpoint samples' noise, and the tie decides which
//! arrival a departure pairs with (measured: 1087, a cylinder crossing
//! a frustum at their tangency, three of the four arms at A's crossing
//! node within 2e-3 rad, the walk pairing across the crossing and A's
//! face walked out and back along five records as one loop). Arms of a
//! planar subdivision do not cross between nodes, so their cyclic order
//! round a node is the order they cross a circle about it, at any
//! radius each reaches: a tied group is ordered where each first
//! reaches half the shortest reach in the group, and keeps its place
//! among the other rays. Whether rays leave along one tangent is asked of
//! their angles in space (`chart_metric`): a chart stretched beside a pole
//! draws rays 40 degrees apart within the cone, and one read off a sample
//! far down its curve was put on its neighbour's other side.

use super::super::chart_singular_nodes::chart_metric::ChartMetric;
use super::super::chart_subdivision::FaceChartSubdivision;
use crate::merge::graph::IntersectionGraph;

/// Rays whose bearings agree within this cone (radians) tie: the
/// twin-slot snap's near-tie cone.
const TIE_CONE: f64 = 0.02;

struct Ray {
    slots: Vec<usize>,
    angle: f64,
    /// Its bearing in space.
    in_space: f64,
    /// The run's chart samples from the branch point outward.
    run: Vec<(f64, f64)>,
}

/// Reorder, within each group of `slots` (angle, is departure,
/// half-edge) whose rays tie within the cone, by where the rays cross
/// a circle about the branch point; `bearing` maps a chart direction to
/// the slot angle (σ and the seam side folded in).
pub(super) fn separate_tangent_rays(
    slots: &mut [(f64, bool, usize)],
    (sub, metric): (&FaceChartSubdivision, Option<&ChartMetric>),
    graph: &IntersectionGraph,
    bearing: &dyn Fn((f64, f64)) -> f64,
) {
    let mut rays = rays_of(slots, (sub, metric), graph);
    if rays.len() < 3 {
        return; // two rays have one cyclic order
    }
    rays.sort_by(|a, b| a.angle.total_cmp(&b.angle));
    let tau = std::f64::consts::TAU;
    let n = rays.len();
    // Start the circular grouping at a gap wider than the cone.
    let Some(start) = (0..n).find(|&i| {
        let prev = rays[(i + n - 1) % n].in_space;
        let gap = popkern_core::geometry::chart::ops::reduce(rays[i].in_space - prev, tau);
        gap >= TIE_CONE
    }) else {
        return; // every ray in one cone: no place to keep
    };
    let mut group: Vec<usize> = vec![start];
    for k in 1..=n {
        let i = (start + k) % n;
        let prev = rays[group[group.len() - 1]].in_space;
        let gap = popkern_core::geometry::chart::ops::reduce(rays[i].in_space - prev, tau);
        if k < n && gap < TIE_CONE {
            group.push(i);
            continue;
        }
        if group.len() > 1 {
            order_group(&group, &rays, slots, bearing);
        }
        group = vec![i];
    }
}

/// The rays at the slots: an arrival and its twin's departure are one
/// geometric ray.
fn rays_of(
    slots: &[(f64, bool, usize)],
    (sub, metric): (&FaceChartSubdivision, Option<&ChartMetric>),
    graph: &IntersectionGraph,
) -> Vec<Ray> {
    let mut rays: Vec<Ray> = Vec::new();
    let mut taken = vec![false; slots.len()];
    for i in 0..slots.len() {
        if taken[i] {
            continue;
        }
        let (angle, is_dep, h) = slots[i];
        taken[i] = true;
        let mut members = vec![i];
        let partner = graph.half_edges[h].twin;
        if let Some(j) = (0..slots.len()).find(|&j| {
            !taken[j] && slots[j].2 == partner && slots[j].1 != is_dep && slots[j].0 == angle
        }) {
            taken[j] = true;
            members.push(j);
        }
        let Some(em) = sub.embeddings.get(&h) else {
            continue;
        };
        let mut run = em.uv.clone();
        if !is_dep {
            run.reverse();
        }
        rays.push(Ray {
            slots: members,
            angle,
            in_space: metric.map_or(angle, |m| m.angle_in_space(angle, sub.sigma)),
            run,
        });
    }
    rays
}

/// Order the rays at `group` by their bearing where each first reaches
/// half the group's shortest reach, spread in that order inside the
/// group's span so the group keeps its place.
fn order_group(
    group: &[usize],
    rays: &[Ray],
    slots: &mut [(f64, bool, usize)],
    bearing: &dyn Fn((f64, f64)) -> f64,
) {
    let tau = std::f64::consts::TAU;
    let reach = |run: &[(f64, f64)]| {
        let o = run[0];
        run.iter()
            .map(|p| ((p.0 - o.0).powi(2) + (p.1 - o.1).powi(2)).sqrt())
            .fold(0.0_f64, f64::max)
    };
    let radius = 0.5
        * group
            .iter()
            .map(|&g| reach(&rays[g].run))
            .fold(f64::INFINITY, f64::min);
    if radius.is_nan() || radius <= 1e-15 {
        return;
    }
    let first = rays[group[0]].angle;
    let mut ranked: Vec<(f64, usize)> = Vec::with_capacity(group.len());
    for &g in group {
        let Some(at) = crossing(&rays[g].run, radius) else {
            return;
        };
        let o = rays[g].run[0];
        let b = bearing((at.0 - o.0, at.1 - o.1));
        // Relative to the group's first ray, in (−π, π].
        let mut rel = popkern_core::geometry::chart::ops::reduce(b - first, tau);
        if rel > std::f64::consts::PI {
            rel -= tau;
        }
        ranked.push((rel, g));
    }
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    if ranked.windows(2).any(|w| w[1].0 - w[0].0 <= 1e-12) {
        return; // still tied past the tangent: coincident runs
    }
    // The group's span, unwrapped from its first ray.
    let rel_angle =
        |g: usize| popkern_core::geometry::chart::ops::reduce(rays[g].angle - first, tau);
    let lo = group
        .iter()
        .map(|&g| rel_angle(g))
        .fold(f64::INFINITY, f64::min);
    let hi = group
        .iter()
        .map(|&g| rel_angle(g))
        .fold(f64::NEG_INFINITY, f64::max);
    let step = (hi - lo).max(1e-9) / (ranked.len() as f64 - 1.0);
    for (k, &(_, g)) in ranked.iter().enumerate() {
        let angle = popkern_core::geometry::chart::ops::reduce(first + lo + step * k as f64, tau);
        for &s in &rays[g].slots {
            slots[s].0 = angle;
        }
    }
}

/// Where `run` (from its first sample outward) first reaches `radius`
/// from its first sample, interpolated on the crossing segment.
fn crossing(run: &[(f64, f64)], radius: f64) -> Option<(f64, f64)> {
    let o = run[0];
    let dist = |p: &(f64, f64)| ((p.0 - o.0).powi(2) + (p.1 - o.1).powi(2)).sqrt();
    for w in run.windows(2) {
        let (d0, d1) = (dist(&w[0]), dist(&w[1]));
        if d1 >= radius {
            let t = if d1 > d0 {
                (radius - d0) / (d1 - d0)
            } else {
                1.0
            };
            let t = t.clamp(0.0, 1.0);
            return Some((
                w[0].0 + (w[1].0 - w[0].0) * t,
                w[0].1 + (w[1].1 - w[0].1) * t,
            ));
        }
    }
    None
}

#[cfg(test)]
#[path = "chart_walk_tangent_rays_tests.rs"]
mod tests;
