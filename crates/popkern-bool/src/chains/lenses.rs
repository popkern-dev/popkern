//! Two pieces from one place to another with nothing between them.
//!
//! Where an edge dips through a surface by less than the resolution beside a
//! place the faces touch in, two arms leave the touch and both end at the one
//! place the edge meets the surface. The area between them is an overlap no
//! deeper than the resolution: the faces lie on each other there, and neither
//! arm parts anything (corpus PW-V 10437: two arms 6e-6 long, 3e-6 apart over
//! a gap of 2e-9).
//!
//! Only a ridge ends the area there. Over a seam the surface runs on and the
//! two arms with it, opening as they go: the pieces before the seam are the
//! tip of a wedge that is no lens, and without them the result kept two of the
//! four arms of its pinch (corpus PT-V 12109).
//!
//! One curve found twice holds nothing between its copies either, and parts
//! what it parts: one of them stays. The two arms of an overlap cross the
//! faces opposite ways, copies the same way (a thread's root across the end
//! of its bolt: with both gone, the end's outline stood open there).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::SurfaceEval as _;

use super::Side;
use super::trimmed::Trimmed;
use crate::tolerance_zone::smooth_edge_rest::is_smooth_at;

/// Places along two pieces the way between them is read at, and across it.
const ALONG: usize = 8;
const ACROSS: usize = 4;
/// A share of a piece either side of a place its way is read over.
const STEP: f64 = 1.0 / 64.0;

/// Takes out of `kept` both pieces of every pair that end on the same two
/// places and hold nothing between them deeper than `reach`, and one of every
/// two that are one curve.
pub(super) fn drop_shallow_lenses(
    (kept, curves): (&mut [Trimmed], &[&CurveOnSurface]),
    sides: [Side<'_>; 2],
    reach: f64,
) {
    let all = |kept: &[Trimmed]| -> Vec<(usize, usize)> {
        let pieces = kept.iter().enumerate();
        pieces
            .flat_map(|(i, t)| (0..t.kept.len()).map(move |j| (i, j)))
            .collect()
    };
    loop {
        let at = all(kept);
        let piece = |(i, j): (usize, usize)| &kept[i].kept[j];
        let copy = at.iter().enumerate().find_map(|(n, &a)| {
            let mut later = at[n + 1..].iter();
            later.find(|&&b| is_copy((piece(a), piece(b)), sides, reach))
        });
        if let Some(&(i, j)) = copy {
            kept[i].kept.remove(j);
            continue;
        }
        let lens = at.iter().enumerate().find_map(|(n, &a)| {
            let mate = at[n + 1..]
                .iter()
                .find(|&&b| holds_nothing((piece(a), piece(b)), sides, reach))?;
            // Closed at both ends: no arm goes on past one.
            let on = |(i, j): (usize, usize)| goes_on(&kept[i].kept[j], curves[i], sides, reach);
            if on(a) || on(*mate) {
                return None;
            }
            Some((a, *mate))
        });
        let Some((a, b)) = lens else {
            return;
        };
        // The later first: the other keeps its place.
        for (i, j) in [b, a] {
            kept[i].kept.remove(j);
        }
    }
}

/// Whether `piece` of `curve` ends where the curve goes on over an edge the
/// body is smooth across.
fn goes_on(
    piece: &CurveOnSurface,
    curve: &CurveOnSurface,
    sides: [Side<'_>; 2],
    reach: f64,
) -> bool {
    let ends = |c: &CurveOnSurface| {
        let (t0, t1) = c.curve_3d.parameter_range();
        [c.curve_3d.point_at(t0), c.curve_3d.point_at(t1)]
    };
    let last = ends(curve);
    let mut inner = ends(piece).into_iter();
    inner.any(|p| {
        let own = last.iter().any(|q| q.distance_to(&p) <= reach);
        !own && sides.iter().any(|side| over_smooth_edge(side, &p, reach))
    })
}

/// Whether `p` lies on an edge of the side's face the body runs on over.
fn over_smooth_edge(side: &Side<'_>, p: &Point3, reach: f64) -> bool {
    let edges = side.brep.face_edges(side.face);
    edges.into_iter().any(|e| {
        let on = side.brep.edges[e].curve.as_ref().is_some_and(|c| {
            let near = c.geometry.closest_point(p);
            near.is_some_and(|t| c.geometry.point_at(t).distance_to(p) <= reach)
        });
        on && is_smooth_at(side.brep, e, p) == Some(true)
    })
}

/// Whether the two are one curve: from the same place to the same, nowhere
/// farther than `reach` apart, and not crossing the faces opposite ways.
fn is_copy((a, b): (&CurveOnSurface, &CurveOnSurface), sides: [Side<'_>; 2], reach: f64) -> bool {
    let Some(way) = same_ends((a, b), reach) else {
        return false;
    };
    let along = |k: usize| k as f64 / ALONG as f64;
    let near = |s: f64| {
        let p = place(a, s);
        let foot = b.curve_3d.closest_point(&p);
        let foot = foot.map(|t| b.curve_3d.point_at(t));
        foot.is_some_and(|q| q.distance_to(&p) <= reach)
    };
    if !(1..ALONG).all(|k| near(along(k))) {
        return false;
    }
    // Which way the curve runs about the two faces' normals, read where they
    // cross the steepest.
    let sense = |c: &CurveOnSurface, s: f64, back: bool| {
        let p = place(c, s);
        let way = place(c, s + STEP) - place(c, s - STEP);
        let normal = |side: Side<'_>| {
            let (u, v) = side.surface.closest_point(&p)?;
            side.surface.normal_at(u, v).normalized()
        };
        let across = normal(sides[0])?.cross(&normal(sides[1])?);
        let read = across.dot(&way.normalized()?);
        Some(if back { -read } else { read })
    };
    let read = (1..ALONG).filter_map(|k| {
        let s = along(k);
        Some((
            sense(a, s, false)?,
            sense(b, way.mate(s), way == Way::Back)?,
        ))
    });
    let steepest = read.max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()));
    steepest.is_none_or(|(x, y)| x * y >= 0.0)
}

/// The place a share `s` of the way along the piece.
fn place(c: &CurveOnSurface, s: f64) -> Point3 {
    let (t0, t1) = c.curve_3d.parameter_range();
    c.curve_3d.point_at(t0 + (t1 - t0) * s)
}

/// How the second of two pieces between the same two places runs beside the
/// first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Way {
    Along,
    Back,
}

impl Way {
    /// The share of the second beside share `s` of the first.
    fn mate(self, s: f64) -> f64 {
        match self {
            Self::Along => s,
            Self::Back => 1.0 - s,
        }
    }
}

/// How the second runs beside the first; `None` where they do not join the
/// same two places, or join one place to itself.
fn same_ends((a, b): (&CurveOnSurface, &CurveOnSurface), reach: f64) -> Option<Way> {
    let one = |p: Point3, q: Point3| p.distance_to(&q) <= reach;
    let [a0, a1] = [0.0, 1.0].map(|s| place(a, s));
    let [b0, b1] = [0.0, 1.0].map(|s| place(b, s));
    if one(a0, a1) {
        None
    } else if one(a0, b0) && one(a1, b1) {
        Some(Way::Along)
    } else if one(a0, b1) && one(a1, b0) {
        Some(Way::Back)
    } else {
        None
    }
}

/// Whether the two run between the same two places and the surfaces stand
/// within `reach` of each other everywhere between them.
fn holds_nothing(
    (a, b): (&CurveOnSurface, &CurveOnSurface),
    sides: [Side<'_>; 2],
    reach: f64,
) -> bool {
    let Some(way) = same_ends((a, b), reach) else {
        return false;
    };
    let gap = |p: Point3| {
        let [on, other] = sides.map(|s| s.surface);
        let (u, v) = on.closest_point(&p)?;
        let q = on.point_at(u, v);
        let (u, v) = other.closest_point(&q)?;
        Some(other.point_at(u, v).distance_to(&q))
    };
    (1..ALONG).all(|k| {
        let s = k as f64 / ALONG as f64;
        let (p, q) = (place(a, s), place(b, way.mate(s)));
        (1..ACROSS).all(|j| {
            let between = p + (q - p) * (j as f64 / ACROSS as f64);
            gap(between).is_some_and(|g| g <= reach)
        })
    })
}

#[cfg(test)]
#[path = "lenses_tests.rs"]
mod tests;
