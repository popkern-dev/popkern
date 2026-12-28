//! The looser fit ([`crate::Fit::Within`]): faces of two bodies a little
//! apart brought together before the boolean.
//!
//! Nothing inside the boolean gets a wider threshold. Each face of the later
//! body that lies within the distance of a face of the earlier takes that
//! face's surface, its boundary brought along
//! ([`BRep::bring_faces_onto`]). The two are then one place as any two such
//! faces are, and the result's edges there are stamped with the gap that was
//! closed ([`Joined`]).

use popkern_core::answer::Answer;
use popkern_core::decision::emit;
use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceOnFace};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::precision::EntityHandle;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::entity_history::{Origin, Source};
use popkern_core::topology::same_place::FaceArea;
use popkern_core::topology::tolerance_policy::{PastCeiling, Touched};
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

use crate::classify::point_in_solid_final;
use crate::decision::BoolDecision;
use crate::error::{BoolError, PointClassification};
use crate::face_boxes::body_face_aabbs;
use crate::options::Fit;

/// How much longer than the fit every edge and wall beside a joined face
/// must be.
const ROOM: f64 = 4.0;
/// Two surfaces turned further apart than this cosine cross; they do not
/// nearly lie together.
const ALONGSIDE: f64 = 0.99;
/// How many resolutions apart faces may be to be named in a decline.
const NEAR: f64 = 100.0;
/// A corner's ball holds the ends of every joined edge there, each a gap
/// away and a gap wide: how many of the widest gap it may reach.
const CORNER: f64 = 4.0;
/// Rounds of halving to find how thick a wall is.
const HALVINGS: usize = 24;

/// Two faces a looser fit joined.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fitted {
    /// Which operands the faces are of, the earlier first.
    pub operands: (usize, usize),
    /// The face of the earlier body, which stayed.
    pub kept: FaceHandle,
    /// The face of the later body, which was brought onto it.
    pub brought: FaceHandle,
    /// The widest gap there was between them.
    pub gap: f64,
    /// Where the faces are.
    pub at: Point3,
}

/// The operands' edges a looser fit joined, with the gap closed at each: by
/// their own account of themselves, so a result can be asked for them.
#[derive(Debug, Default)]
pub(crate) struct Joined {
    edges: Vec<(Source, f64)>,
    /// The faces brought together.
    pub(crate) faces: Vec<Fitted>,
}

impl Joined {
    /// `result`'s edges that are joined ones stamped with the gap that was
    /// closed there. The bodies meet exactly once one is brought onto the
    /// other, so nothing measured in the result would say it.
    pub(crate) fn stamp(&self, result: &mut BRep) {
        if self.edges.is_empty() {
            return;
        }
        let found: Vec<(EdgeHandle, f64)> = result
            .edges
            .keys()
            .filter_map(|e| {
                let Origin::Piece(of) = result.origin(EntityHandle::Edge(e)) else {
                    return None;
                };
                let gaps = self.edges.iter().filter(|(s, _)| of.contains(s));
                gaps.map(|&(_, gap)| gap).reduce(f64::max).map(|g| (e, g))
            })
            .collect();
        let widest = found.iter().fold(0.0, |w: f64, &(_, gap)| w.max(gap));
        result.settle_tolerances(&Touched {
            edge_floors: found,
            past_ceiling: PastCeiling::Admit,
            growth_bound: Some(CORNER * widest),
            ..Touched::default()
        });
    }
}

/// `body` with its faces that lie within `fit` of the `kept` bodies' brought
/// onto them, the edges that joined added to `joined`. Untouched at the
/// default fit.
///
/// # Errors
///
/// [`BoolError::FitTooLarge`], [`BoolError::DegenerateInput`] for a fit that
/// is no distance, or a face that would not go ([`BoolError::CoreError`]).
pub(crate) fn close_gaps(
    kept: &[&BRep],
    mut body: BRep,
    fit: Fit,
    joined: &mut Joined,
) -> Result<BRep, BoolError> {
    let Fit::Within(fit) = fit else {
        return Ok(body);
    };
    if !(fit.is_finite() && fit >= 0.0) {
        return Err(BoolError::DegenerateInput(format!(
            "a fit is a distance in metres, not {fit}"
        )));
    }
    let pairs = near_pairs(kept, &body, fit);
    if pairs.is_empty() {
        return Ok(body);
    }
    for pair in &pairs {
        for (solid, face) in [(kept[pair.operands.0], pair.kept), (&body, pair.brought)] {
            room(solid, face, fit)?;
        }
    }
    // A face with no boundary to read which way it faces at stays.
    let laid = |pair: &Fitted| {
        let on = laid_on(kept[pair.operands.0], pair.kept, &body, pair.brought)?;
        Some((*pair, (pair.brought, on)))
    };
    let (pairs, onto): (Vec<Fitted>, Vec<_>) = pairs.iter().filter_map(laid).unzip();
    body.bring_faces_onto(&onto)?;
    for pair in &pairs {
        let edges = body.face_edges(pair.brought);
        let sources = edges.into_iter().map(|e| (body.source(e), pair.gap));
        joined.edges.extend(sources);
        joined.faces.push(*pair);
        emit(BoolDecision::GapClosed(*pair));
    }
    Ok(body)
}

/// Where an operation on `bodies` declined with `error` and faces of two of
/// them lie nearly together, up to a hundred resolutions apart: the widest
/// such gap. [`Fit::Within`] that distance would close it. `None` where the
/// error is not of the geometry, or no faces lie so.
pub fn gap_to_close(error: &BoolError, bodies: &[&BRep]) -> Option<Fitted> {
    let elsewhere = matches!(
        error,
        BoolError::Cancelled
            | BoolError::DegenerateInput(_)
            | BoolError::FitTooLarge { .. }
            | BoolError::NoIntersection
            | BoolError::OpenShellNotSupported { .. }
            | BoolError::SystemError(_)
            | BoolError::TooManyBodies { .. }
            | BoolError::UnsupportedBodyKind { .. }
    );
    if elsewhere {
        return None;
    }
    let within = NEAR * Tolerance::default().linear();
    (1..bodies.len())
        .flat_map(|k| near_pairs(&bodies[..k], bodies[k], within))
        .max_by(|x, y| x.gap.total_cmp(&y.gap))
}

/// The pairs of faces farther apart than the reach and within `fit`, each
/// face of `body` with the nearest of `kept`.
fn near_pairs(kept: &[&BRep], body: &BRep, fit: f64) -> Vec<Fitted> {
    let reach = Tolerance::default().linear_reach();
    let boxes: Vec<_> = kept.iter().map(|b| body_face_aabbs(b)).collect();
    let mut found = Vec::new();
    for (g, box_g) in &body_face_aabbs(body) {
        let mut area_g = None;
        let mut nearest: Option<Fitted> = None;
        let earlier = boxes.iter().enumerate();
        for (k, (f, box_f)) in earlier.flat_map(|(k, b)| b.iter().map(move |b| (k, b))) {
            if !box_f.overlaps(box_g, fit) {
                continue;
            }
            let area_g = area_g.get_or_insert_with(|| FaceArea::boxed(body, *g, box_g.clone()));
            let (Some(x), Some(y)) = (FaceArea::boxed(kept[k], *f, box_f.clone()), area_g.as_ref())
            else {
                continue;
            };
            let Some(gap) = x.lies_with(y, fit).same() else {
                continue;
            };
            let Some(at) = beside_all_over(kept[k], *f, body, *g, fit) else {
                continue;
            };
            if nearest.as_ref().is_none_or(|n| gap < n.gap) {
                nearest = Some(Fitted {
                    operands: (k, kept.len()),
                    kept: *f,
                    brought: *g,
                    gap,
                    at,
                });
            }
        }
        found.extend(nearest.filter(|n| n.gap > reach));
    }
    found
}

/// Whether the whole boundary of `g` lies within `fit` of `f`'s surface, the
/// two running alongside there: `g` can take the surface without any of it
/// going farther. A point of it.
fn beside_all_over(
    kept: &BRep,
    f: FaceHandle,
    body: &BRep,
    g: FaceHandle,
    fit: f64,
) -> Option<Point3> {
    let surface = |b: &BRep, face| Some(b.faces.get(face)?.surface.as_ref()?.geometry.clone());
    let (on, own) = (surface(kept, f)?, surface(body, g)?);
    let boundary = body.face_outer_loop_sample_positions(g, 5);
    let alongside = |p: &Point3| {
        let ((u, v), (s, t)) = (on.closest_point(p)?, own.closest_point(p)?);
        let turned = on
            .normal_at(u, v)
            .normalized()?
            .dot(&own.normal_at(s, t).normalized()?);
        Some(on.point_at(u, v).distance_to(p) <= fit && turned.abs() > ALONGSIDE)
    };
    boundary
        .iter()
        .all(|p| alongside(p) == Some(true))
        .then(|| boundary.first().copied())
        .flatten()
}

/// Face `f`'s surface as face `g` is to carry it: facing as `g` did.
fn laid_on(kept: &BRep, f: FaceHandle, body: &BRep, g: FaceHandle) -> Option<SurfaceOnFace> {
    let on = kept.faces.get(f)?.surface.as_ref()?;
    let own = body.faces.get(g)?.surface.as_ref()?;
    let p = body.face_outer_loop_positions(g).first().copied()?;
    let normal = |s: &SurfaceOnFace| {
        let (u, v) = s.geometry.closest_point(&p)?;
        Some(s.geometry.normal_at(u, v))
    };
    let alike = normal(on)?.dot(&normal(own)?) > 0.0;
    Some(SurfaceOnFace {
        geometry: on.geometry.clone(),
        orientation: own.orientation == alike,
    })
}

/// Whether `fit` leaves the edges and the wall beside `face` standing.
fn room(solid: &BRep, face: FaceHandle, fit: f64) -> Result<(), BoolError> {
    let ends: std::collections::BTreeSet<_> = solid
        .half_edges
        .values()
        .filter(|h| solid.loops.get(h.loop_).is_some_and(|l| l.face == face))
        .map(|h| h.origin)
        .collect();
    for (e, edge) in solid.edges.iter() {
        let Some((v0, v1)) = solid.edge_vertices(e) else {
            continue;
        };
        if !(ends.contains(&v0) || ends.contains(&v1)) {
            continue;
        }
        let Some(curve) = edge.curve.as_ref() else {
            continue;
        };
        let length = along(curve);
        if length < ROOM * fit {
            return Err(BoolError::FitTooLarge {
                fit,
                limit: length / ROOM,
                at: solid.vertices[v0].position,
            });
        }
    }
    // Without volume there is no wall behind its faces.
    if solid.solid_regions().is_empty() {
        return Ok(());
    }
    let boxes = body_face_aabbs(solid);
    let inside = |p: &Point3| {
        point_in_solid_final(p, solid, &boxes) == Answer::Known(PointClassification::Inside)
    };
    let Some((at, across)) = middle(solid, face) else {
        return Ok(());
    };
    // Into the material is whichever way finds more of it.
    let depth = |way: Vec3| {
        let deep = |d: f64| inside(&(at + way * d));
        let steps = [0.25, 0.5, 0.75, 1.0].map(|k| k * ROOM * fit);
        let Some(past) = steps.into_iter().find(|&d| !deep(d)) else {
            return f64::INFINITY;
        };
        let (mut thin, mut thick) = (0.0, past);
        for _ in 0..HALVINGS {
            let half = 0.5 * (thin + thick);
            if deep(half) {
                thin = half;
            } else {
                thick = half;
            }
        }
        thin
    };
    let thick = depth(across).max(depth(-across));
    if thick.is_infinite() {
        return Ok(());
    }
    Err(BoolError::FitTooLarge {
        fit,
        limit: thick / ROOM,
        at,
    })
}

/// How long an edge's curve is, from chords of it.
fn along(curve: &CurveOnEdge) -> f64 {
    const CHORDS: usize = 16;
    let at = |i: usize| {
        let t = curve.t_start + (curve.t_end - curve.t_start) * i as f64 / CHORDS as f64;
        curve.geometry.point_at(t)
    };
    (0..CHORDS).map(|i| at(i).distance_to(&at(i + 1))).sum()
}

/// A point of `face` well inside it and the way across it there.
pub(crate) fn middle(solid: &BRep, face: FaceHandle) -> Option<(Point3, Vec3)> {
    let surface = solid.faces.get(face)?.surface.as_ref()?;
    let boundary = solid.face_outer_loop_sample_positions(face, 5);
    let ((u0, u1), (v0, v1)) = popkern_core::geometry::uv_projection::exact_bounded_parameter_range(
        &boundary,
        &surface.geometry,
    );
    const N: usize = 8;
    let at = |lo: f64, hi: f64, i: usize| lo + (hi - lo) * (i as f64 + 0.5) / N as f64;
    let mut order: Vec<(usize, usize)> = (0..N * N).map(|k| (k / N, k % N)).collect();
    let off = |i: usize| (2 * i + 1).abs_diff(N);
    order.sort_by_key(|&(i, j)| off(i) + off(j));
    order.into_iter().find_map(|(i, j)| {
        let (u, v) = (at(u0, u1, i), at(v0, v1, j));
        let holds = solid.face_uv_trim_containment(face, &surface.geometry, u, v)?;
        if holds != popkern_core::validation::FaceUvContainment::Interior {
            return None;
        }
        let across = surface.geometry.normal_at(u, v).normalized()?;
        Some((surface.geometry.point_at(u, v), across))
    })
}

#[cfg(test)]
#[path = "fit_tests.rs"]
mod tests;
