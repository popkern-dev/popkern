//! Faces on one surface, one chart: interiors apart by their trims
//! (audit G3). A face parted at a pinch (`BRep::split_face_at_pinch`)
//! leaves its pieces on the face's own surface, meeting at the vertex,
//! so their uv boxes overlap and the box test of
//! `self_intersection_same_surface` cannot clear them; the surface
//! solver then reads identical geometry as coincident everywhere
//! (measured: a ball face's two pieces at a tangent crossing flagged as
//! self-intersecting, tier scene 11037). On one surface the faces'
//! domains lie in one chart: their interiors are apart when their outer
//! loops' uv polygons cross nowhere and neither holds a sample of the
//! other strictly inside. Touching at a vertex or along a boundary is
//! not an overlap.

use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};
use uv_segment_index::IndexedPolygon;

#[path = "uv_segment_index.rs"]
mod uv_segment_index;

type Uv = (f64, f64);

impl BRep {
    /// Whether faces `a` and `b`'s pair is exempt as one surface's
    /// patches apart: coincident analytic surfaces whose boxes are apart
    /// (`same_surface_domains_disjoint`), or one geometry whose outer
    /// trims are apart in its chart.
    pub(super) fn same_surface_apart(
        &self,
        (a, b): (FaceHandle, FaceHandle),
        (geom_a, geom_b): (&SurfaceGeometry, &SurfaceGeometry),
        (positions_a, positions_b): (&[crate::geometry::Point3], &[crate::geometry::Point3]),
    ) -> bool {
        super::self_intersection_same_surface::same_surface_domains_disjoint(
            (geom_a, geom_b),
            (positions_a, positions_b),
            &Tolerance::default(),
        ) || (geom_a == geom_b && self.same_chart_outer_domains_apart(a, b, geom_a))
    }

    /// Whether faces `a` and `b`, both on `surface` (one geometry, one
    /// chart), have outer domains whose interiors are apart; `false`
    /// when either loop's pcurves cannot be sampled (the full check
    /// decides).
    pub(super) fn same_chart_outer_domains_apart(
        &self,
        a: FaceHandle,
        b: FaceHandle,
        surface: &SurfaceGeometry,
    ) -> bool {
        let periods = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        let (Some(pa), Some(mut pb)) = (
            self.outer_uv_polygon(a, surface, periods),
            self.outer_uv_polygon(b, surface, periods),
        ) else {
            return false;
        };
        // One chart, possibly lifted a period apart: align by centroid.
        let (ca, cb) = (centroid(&pa), centroid(&pb));
        let shift =
            |d: f64, p: Option<f64>| p.filter(|p| *p > 0.0).map_or(0.0, |p| (d / p).round() * p);
        let (su, sv) = (shift(ca.0 - cb.0, periods.0), shift(ca.1 - cb.1, periods.1));
        for q in &mut pb {
            *q = (q.0 + su, q.1 + sv);
        }
        let span = extent(&pa).max(extent(&pb));
        let margin = 1.0e-9 * (1.0 + span);
        let (ia, ib) = (IndexedPolygon::new(&pa), IndexedPolygon::new(&pb));
        !polygons_cross(&ia, &ib, margin)
            && !holds_strictly(&ia, &ib, margin)
            && !holds_strictly(&ib, &ia, margin)
    }

    /// The outer loop's pcurve samples of `face`, unwrapped along the
    /// loop so they stay chart-continuous across a seam.
    fn outer_uv_polygon(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        periods: (Option<f64>, Option<f64>),
    ) -> Option<Vec<Uv>> {
        let outer = self.faces.get(face)?.outer_loop;
        let start = self.loops.get(outer)?.half_edge;
        let mut fins = vec![start];
        while let Some(next) = self.half_edges.get(*fins.last()?).map(|h| h.next) {
            if next == start || fins.len() > self.half_edges.len() {
                break;
            }
            fins.push(next);
        }
        let mut polygon: Vec<Uv> = Vec::new();
        for h in fins {
            for (u, v) in self.half_edge_uv_samples(h, surface).ok()? {
                let near = |x: f64, prev: f64, p: Option<f64>| {
                    p.filter(|p| *p > 0.0)
                        .map_or(x, |p| x + ((prev - x) / p).round() * p)
                };
                let q = match polygon.last() {
                    Some(&(pu, pv)) => (near(u, pu, periods.0), near(v, pv, periods.1)),
                    None => (u, v),
                };
                polygon.push(q);
            }
        }
        (polygon.len() >= 3).then_some(polygon)
    }
}

fn centroid(p: &[Uv]) -> Uv {
    let n = p.len() as f64;
    let (su, sv) = p.iter().fold((0.0, 0.0), |(a, b), q| (a + q.0, b + q.1));
    (su / n, sv / n)
}

fn extent(p: &[Uv]) -> f64 {
    let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    for q in p {
        lo = (lo.0.min(q.0), lo.1.min(q.1));
        hi = (hi.0.max(q.0), hi.1.max(q.1));
    }
    (hi.0 - lo.0).max(hi.1 - lo.1)
}

fn orient(a: Uv, b: Uv, c: Uv) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// Whether an edge of `p` crosses an edge of `q` properly: each strictly
/// on both sides of the other by more than `margin` (relative to its
/// length), so segments meeting at an end or along a line do not count.
/// Only `q`'s segments whose boxes meet the edge's box are tried.
fn polygons_cross(p: &IndexedPolygon, q: &IndexedPolygon, margin: f64) -> bool {
    (0..p.poly.len()).any(|i| {
        let (a, b) = p.segment(i);
        let lab = ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
        let (bx0, bx1) = ((a.0.min(b.0), a.1.min(b.1)), (a.0.max(b.0), a.1.max(b.1)));
        q.any_near(bx0, bx1, |j| {
            let (c, d) = q.segment(j);
            if c.0.max(d.0) < bx0.0
                || c.0.min(d.0) > bx1.0
                || c.1.max(d.1) < bx0.1
                || c.1.min(d.1) > bx1.1
            {
                return false;
            }
            let lcd = ((d.0 - c.0).powi(2) + (d.1 - c.1).powi(2)).sqrt();
            let (o1, o2) = (orient(a, b, c), orient(a, b, d));
            let (o3, o4) = (orient(c, d, a), orient(c, d, b));
            let apart = |x: f64, len: f64| x.abs() > margin * len.max(f64::MIN_POSITIVE);
            apart(o1, lab)
                && apart(o2, lab)
                && apart(o3, lcd)
                && apart(o4, lcd)
                && (o1 > 0.0) != (o2 > 0.0)
                && (o3 > 0.0) != (o4 > 0.0)
        })
    })
}

/// Whether polygon `p` holds a sample of `q` strictly inside (winding
/// number non-zero, further than `margin` from its boundary): each
/// edge's midpoint, and a witness a ten-thousandth of `q`'s extent
/// inside `q` from it (so a face laid over another, its edges on the
/// other's, is held), are tried; a polygon touching `p` only at shared
/// vertices or along its edges is not held.
fn holds_strictly(p: &IndexedPolygon, q: &IndexedPolygon, margin: f64) -> bool {
    let inward = if signed_area(q.poly) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    let step = (1.0e-4 * extent(q.poly)).max(10.0 * margin);
    (0..q.poly.len()).any(|i| {
        let (c, d) = q.segment(i);
        let m = ((c.0 + d.0) * 0.5, (c.1 + d.1) * 0.5);
        let len = ((d.0 - c.0).powi(2) + (d.1 - c.1).powi(2)).sqrt();
        if strictly_in(p, m, margin) {
            return true;
        }
        if len <= 0.0 {
            return false;
        }
        // The left normal points into a counter-clockwise polygon.
        let n = (-(d.1 - c.1) / len * inward, (d.0 - c.0) / len * inward);
        let w = (m.0 + n.0 * step, m.1 + n.1 * step);
        strictly_in(q, w, margin) && strictly_in(p, w, margin)
    })
}

/// Whether `m` lies inside `p` (winding number non-zero) and further
/// than `margin` from its boundary.
fn strictly_in(p: &IndexedPolygon, m: Uv, margin: f64) -> bool {
    winding(p, m) != 0 && !within_of_boundary(p, m, margin)
}

fn signed_area(p: &[Uv]) -> f64 {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        * 0.5
}

/// The winding number of `p` about `m`: only segments straddling the
/// line `v = m.1` contribute, and the v bands offer each of them once.
fn winding(p: &IndexedPolygon, m: Uv) -> i32 {
    let mut w = 0;
    for &i in p.band_at(m.1) {
        let (a, b) = p.segment(i as usize);
        if a.1 <= m.1 {
            if b.1 > m.1 && orient(a, b, m) > 0.0 {
                w += 1;
            }
        } else if b.1 <= m.1 && orient(a, b, m) < 0.0 {
            w -= 1;
        }
    }
    w
}

/// Whether some segment of `p` lies within `margin` of `m`. Segments are
/// read in a box twice the margin about `m`, so every segment whose
/// distance comes out at or under the margin is read.
fn within_of_boundary(p: &IndexedPolygon, m: Uv, margin: f64) -> bool {
    let r = 2.0 * margin;
    p.any_near((m.0 - r, m.1 - r), (m.0 + r, m.1 + r), |i| {
        segment_distance(p.segment(i), m) <= margin
    })
}

fn segment_distance((a, b): (Uv, Uv), m: Uv) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 {
        (((m.0 - a.0) * dx + (m.1 - a.1) * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    ((a.0 + t * dx - m.0).powi(2) + (a.1 + t * dy - m.1).powi(2)).sqrt()
}

#[cfg(test)]
#[path = "self_intersection_same_surface_pieces_tests.rs"]
mod tests;
