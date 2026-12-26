//! A face's trim outline in its chart, traced once for many questions
//! about one point's surroundings (PK-1424).
//!
//! The trim classifier traces a face's loops anew for every query. A sum
//! over a face's chart asks about thousands of cells, so it traces them
//! once ([`FaceOutline::about`]), chords refined where they pass near the
//! point the sum is about, and a cell no chord crosses is answered whole
//! ([`FaceOutline::crossing`]).

use crate::geometry::Point3;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::uv_projection::project_point_to_uv;
use crate::topology::{BRep, FaceHandle};

use super::material_sense::ChartWindow;
use super::self_intersection_trim::{
    OutlineRefine, Periods, TrimContainmentForSense, UvPointForSense, chart_periods,
    uv_loop_containment,
};

/// A chord is refined while the point is within this many of its
/// sagittas: what the chord cuts off is then small seen from the point.
const REFINED_WITHIN: f64 = 32.0;
/// The refinement's floor, as a share of the chart window.
const REFINED_TO: f64 = 1.0e-9;
/// A middle this near a chord, in the chart, is on it.
const ON_CHORD: f64 = 1.0e-12;

/// A chord of the outline.
pub(super) type Chord = [(f64, f64); 2];

/// A face's loops as chart polygons.
pub(super) struct FaceOutline {
    outer: Vec<UvPointForSense>,
    holes: Vec<Vec<UvPointForSense>>,
    periods: Periods,
    /// Every chord, at each period image reaching the window.
    pub(super) chords: Vec<Chord>,
}

impl FaceOutline {
    /// `face`'s outline over its chart `window`, refined about `q`.
    /// `None` where its outer loop has no polygon.
    pub(super) fn about(
        body: &BRep,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        window: ChartWindow,
        q: &Point3,
    ) -> Option<Self> {
        let ((u0, u1), (v0, v1)) = window;
        let middle = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let (u, v) = project_point_to_uv(surface, q)
            .filter(|(u, v)| u.is_finite() && v.is_finite())
            .unwrap_or(middle);
        let refine = OutlineRefine {
            band: REFINED_TO * (u1 - u0).abs().max((v1 - v0).abs()),
            reach: REFINED_WITHIN,
        };
        let polygon =
            |l| body.loop_uv_polygon_refined(l, surface, UvPointForSense { u, v }, refine);
        let data = body.faces.get(face)?;
        let outer = polygon(data.outer_loop)?;
        let holes: Vec<_> = data
            .inner_loops
            .iter()
            // A sheet's free-boundary mirror is no hole (PK-978).
            .filter(|&&l| !body.is_mirror_loop(face, l))
            .filter_map(|&l| polygon(l))
            .collect();
        let periods = chart_periods(surface);
        let mut chords = Vec::new();
        for ring in std::iter::once(&outer).chain(&holes) {
            push_chords(ring, periods, window, &mut chords);
        }
        Some(Self {
            outer,
            holes,
            periods,
            chords,
        })
    }

    /// Whether the chart point (`u`, `v`) is inside the outline.
    pub(super) fn holds(&self, u: f64, v: f64) -> bool {
        let read = |ring: &[UvPointForSense]| {
            uv_loop_containment(UvPointForSense { u, v }, ring, ON_CHORD, self.periods)
        };
        read(&self.outer) == TrimContainmentForSense::Interior
            && self
                .holes
                .iter()
                .all(|h| read(h) == TrimContainmentForSense::Outside)
    }

    /// Those of `among` (indices of [`Self::chords`]) that may cross the
    /// box of middle `at` and half sides `half`: every one that does,
    /// and maybe one passing a corner.
    pub(super) fn crossing(&self, among: &[u32], at: (f64, f64), half: (f64, f64)) -> Vec<u32> {
        among
            .iter()
            .copied()
            .filter(|&i| {
                let [a, b] = self.chords[i as usize];
                let (ax, ay) = (a.0 - at.0, a.1 - at.1);
                let (bx, by) = (b.0 - at.0, b.1 - at.1);
                let apart = |p: f64, q: f64, h: f64| p.min(q) > h || p.max(q) < -h;
                if apart(ax, bx, half.0) || apart(ay, by, half.1) {
                    return false;
                }
                // The chord's own normal, the last axis to part them.
                let (nx, ny) = (ay - by, bx - ax);
                (ax * nx + ay * ny).abs() <= half.0 * nx.abs() + half.1 * ny.abs()
            })
            .collect()
    }
}

/// `ring`'s chords at each period image whose box reaches `window`.
fn push_chords(
    ring: &[UvPointForSense],
    periods: Periods,
    ((u0, u1), (v0, v1)): ChartWindow,
    out: &mut Vec<Chord>,
) {
    // How far each period image reaching the window lies.
    let images = |lo: f64, hi: f64, w0: f64, w1: f64, period: Option<f64>| match period {
        None => vec![0.0],
        Some(p) => ((((w0 - hi) / p).floor() as i64)..=(((w1 - lo) / p).ceil() as i64))
            .map(|k| k as f64 * p)
            .collect(),
    };
    for (k, a) in ring.iter().enumerate() {
        let b = &ring[(k + 1) % ring.len()];
        let along_v = images(a.v.min(b.v), a.v.max(b.v), v0, v1, periods.1);
        for du in images(a.u.min(b.u), a.u.max(b.u), u0, u1, periods.0) {
            for &dv in &along_v {
                out.push([(a.u + du, a.v + dv), (b.u + du, b.v + dv)]);
            }
        }
    }
}
