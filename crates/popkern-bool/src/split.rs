//! A body's faces split along curves already cut to them.
//!
//! The chains (`crate::chains`) say where a curve lies on both of its faces.
//! What is left is where the curves of one face meet each other and its
//! seams. Each is cut there once, for every face it lies on, so the faces
//! either side of a curve get the same edges; then each piece is made an
//! edge of the face it runs across.

use std::collections::{BTreeMap, BTreeSet};

use popkern_core::euler::EulerError;
use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry, CurveOnEdge, WindowProjection};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, LoopHandle};

use crate::chains::Laid;
use crate::error::BoolError;
use crate::intersect_edge_face::faces_of_edge;

/// A curve to split along, and the faces of the body it lies on.
pub(crate) struct Cut<'a> {
    pub faces: Vec<FaceHandle>,
    pub curve: &'a CurveOnSurface,
}

/// A body split along curves.
pub(crate) struct Split {
    pub body: BRep,
    /// The face each new face was split from.
    from: BTreeMap<FaceHandle, FaceHandle>,
}

impl Split {
    /// The face of the body given that `face` is all or part of.
    pub fn origin(&self, face: FaceHandle) -> FaceHandle {
        self.from.get(&face).copied().unwrap_or(face)
    }

    /// Splits `body` along `cuts`. A curve that parts no face (it ends inside
    /// one) is not left on it.
    ///
    /// # Errors
    ///
    /// [`BoolError::SplitFailed`] naming the face, and why its curve could not
    /// be made an edge of it.
    pub fn along(mut body: BRep, cuts: &[Cut<'_>]) -> Result<Self, BoolError> {
        give_curves(&mut body, cuts);
        let stops = stops(&body, cuts);
        let mut split = Self {
            body,
            from: BTreeMap::new(),
        };
        let mut pieces: BTreeMap<FaceHandle, Vec<FaceHandle>> = BTreeMap::new();
        let mut made = Vec::new();
        let lone = vertex_loops(&split.body);
        for (cut, stops) in cuts.iter().zip(&stops) {
            let geometry = CurveGeometry::Nurbs(cut.curve.curve_3d.clone());
            for &face in &cut.faces {
                let pieces = pieces.entry(face).or_insert_with(|| vec![face]);
                for s in stops.windows(2) {
                    let piece = CurveOnEdge {
                        geometry: geometry.clone(),
                        t_start: s[0],
                        t_end: s[1],
                    };
                    let done = split.body.imprint_curve(pieces, &piece);
                    let Some(edge) = done.map_err(|why| failed(face, why))? else {
                        continue;
                    };
                    made.push((edge.edge, face));
                    if let Some(new) = edge.new_face {
                        pieces.push(new);
                        split.from.insert(new, face);
                    }
                }
            }
        }
        split.drop_what_parts_nothing(&made, &lone)?;
        Ok(split)
    }

    /// Takes out the `made` edges with one face on both sides, and the
    /// vertices only they held (`lone` were there before).
    fn drop_what_parts_nothing(
        &mut self,
        made: &[(EdgeHandle, FaceHandle)],
        lone: &BTreeSet<LoopHandle>,
    ) -> Result<(), BoolError> {
        for &(edge, face) in made {
            // A later curve may have split it; its own handle is one part.
            if faces_of_edge(&self.body, edge).is_some_and(|(f, g)| f == g) {
                self.body
                    .kill_imprinted_edge(edge)
                    .map_err(|why| failed(face, why))?;
            }
        }
        for l in vertex_loops(&self.body).difference(lone) {
            let face = self.body.loops[*l].face;
            self.body
                .kill_vertex_loop(*l)
                .map_err(|why| failed(face, why))?;
        }
        Ok(())
    }
}

/// Gives the edges of the faces to cut that have no curve the one the chains
/// read them by, the segment between their vertices.
fn give_curves(body: &mut BRep, cuts: &[Cut<'_>]) {
    for &face in cuts.iter().flat_map(|c| &c.faces) {
        for edge in body.face_edges(face) {
            if body.edges.get(edge).is_none_or(|e| e.curve.is_some()) {
                continue;
            }
            let Some((from, to)) = body.edge_vertices(edge) else {
                continue;
            };
            let origin = body.vertices[from].position;
            let direction = body.vertices[to].position - origin;
            let segment = CurveOnEdge {
                geometry: CurveGeometry::Line { origin, direction },
                t_start: 0.0,
                t_end: 1.0,
            };
            body.set_edge_curve(edge, Some(segment));
        }
    }
}

fn failed(face: FaceHandle, why: EulerError) -> BoolError {
    BoolError::SplitFailed {
        face,
        why: Box::new(why),
    }
}

fn vertex_loops(body: &BRep) -> BTreeSet<LoopHandle> {
    body.faces
        .keys()
        .flat_map(|f| body.face_vertex_loops(f))
        .collect()
}

/// Where each cut is to be cut into edges: its ends, where another cut of one
/// of its faces crosses it or ends on it, and where it crosses a seam. A
/// closed one with no such place is cut opposite its closure.
fn stops(body: &BRep, cuts: &[Cut<'_>]) -> Vec<Vec<f64>> {
    let seams = seams(body);
    let curves: Vec<(CurveGeometry, (f64, f64))> = cuts
        .iter()
        .map(|c| {
            let range = c.curve.curve_3d.parameter_range();
            (CurveGeometry::Nurbs(c.curve.curve_3d.clone()), range)
        })
        .collect();
    (cuts.iter().enumerate())
        .map(|(k, cut)| {
            let own = &cut.curve.curve_3d;
            let (t0, t1) = curves[k].1;
            let window = WindowProjection::new(own, t0, t1);
            let reach = Tolerance::default().linear_reach() + cut.curve.account.certainty.gap();
            let mut at = Vec::new();
            for &face in &cut.faces {
                let Some(surface) = surface_of(body, face) else {
                    continue;
                };
                let crossed = |curve: &CurveGeometry, range: (f64, f64), gap: f64| {
                    (Laid::on(surface, curve, range).crossings(own, reach + gap))
                        .into_iter()
                        .map(|t| window.closest(&curve.point_at(t)))
                        .collect::<Vec<_>>()
                };
                for &e in seams.get(&face).into_iter().flatten() {
                    if let Some(c) = body.edges.get(e).and_then(|e| e.curve.as_ref()) {
                        at.extend(crossed(&c.geometry, (c.t_start, c.t_end), 0.0));
                    }
                }
                for (j, other) in cuts.iter().enumerate() {
                    if j == k || !other.faces.contains(&face) {
                        continue;
                    }
                    let (curve, range) = &curves[j];
                    let gap = other.curve.account.certainty.gap();
                    at.extend(crossed(curve, *range, gap));
                    for end in [range.0, range.1].map(|t| curve.point_at(t)) {
                        let t = window.closest(&end);
                        if own.point_at(t).distance_to(&end) <= reach + gap {
                            at.push(t);
                        }
                    }
                }
            }
            at.sort_by(f64::total_cmp);
            let far = |a: f64, b: f64| own.point_at(a).distance_to(&own.point_at(b)) > reach;
            let mut stops = vec![t0];
            for t in at {
                let last = stops[stops.len() - 1];
                if far(last, t) && far(t, t1) {
                    stops.push(t);
                }
            }
            if stops.len() == 1 && !far(t0, t1) {
                stops.push(0.5 * (t0 + t1));
            }
            stops.push(t1);
            stops
        })
        .collect()
}

fn surface_of(body: &BRep, face: FaceHandle) -> Option<&SurfaceGeometry> {
    Some(&body.faces.get(face)?.surface.as_ref()?.geometry)
}

/// Each face's seams.
fn seams(body: &BRep) -> BTreeMap<FaceHandle, Vec<EdgeHandle>> {
    let mut out: BTreeMap<FaceHandle, Vec<EdgeHandle>> = BTreeMap::new();
    for e in body.edges.keys() {
        if let Some((f, g)) = faces_of_edge(body, e)
            && f == g
        {
            out.entry(f).or_default().push(e);
        }
    }
    out
}

#[cfg(test)]
#[path = "split_tests.rs"]
mod tests;
