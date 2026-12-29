//! Whether two entities holding a contact point touch there, or only run
//! together into an edge of both beside it.
//!
//! Two faces that cross at a shallow angle lie within the resolution of each
//! other for some way beside the edge they meet in. A point there is held by
//! both, and neither touches the other: they are neighbours. A cone's rim
//! touched a ring's skin 0.7 um from the edge the cone's wall and the ring
//! met in, and the wall and the skin, neighbours there, were read as a body
//! touching itself (corpus CT-E 5860).

use std::collections::BTreeSet;

use crate::geometry::Point3;
use crate::geometry::curve::{CurveEval, WindowProjection};
use crate::geometry::surface::SurfaceEval;
use crate::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

/// Places read between a point and the edge beside it.
const BETWEEN: usize = 8;

/// What of a body holds a point.
pub(super) struct Holder {
    /// The faces it belongs to; the face itself for one holding it inside.
    faces: Vec<FaceHandle>,
    /// Whether it is a face holding the point inside.
    inside: bool,
}

impl BRep {
    /// Whether everything of the body standing at `p` runs together into the
    /// edges beside it (module doc): two parts met there touch nowhere.
    pub fn is_one_neighbourhood_at(&self, p: &Point3) -> bool {
        let tol = crate::tolerance::Tolerance::default().linear_reach();
        self.one_neighbourhood(&self.holders_of(p, tol), p, tol)
    }

    /// The vertices within `tol` of `p`, the edges holding it inside, and the
    /// faces holding it inside with no vertex there.
    pub(super) fn holders_of(&self, p: &Point3, tol: f64) -> Vec<Holder> {
        let near = |v: VertexHandle| self.vertices[v].position.distance_to(p) <= tol;
        let on_face = |f: FaceHandle| Holder {
            faces: vec![f],
            inside: true,
        };
        let at_vertex = |v: VertexHandle| Holder {
            faces: self
                .faces
                .keys()
                .filter(|&f| self.face_vertices(f).contains(&v))
                .collect(),
            inside: false,
        };
        let on_edge = |e: EdgeHandle| Holder {
            faces: self.faces_about(e).into_iter().collect(),
            inside: false,
        };
        let vertices = self.vertices.keys().filter(|&v| near(v)).map(at_vertex);
        let edges = self.edges.keys();
        let edges = edges
            .filter(|&e| self.edge_interior_holds(e, p, tol))
            .map(on_edge);
        let faces = self.faces.keys().filter(|&f| {
            self.face_interior_holds(f, p, tol) && !self.face_vertices(f).into_iter().any(near)
        });
        vertices.chain(edges).chain(faces.map(on_face)).collect()
    }

    /// Whether `holders` stand at `p` in one neighbourhood: each a neighbour
    /// of another across an edge they lie together all the way to.
    pub(super) fn one_neighbourhood(&self, holders: &[Holder], p: &Point3, tol: f64) -> bool {
        let mut reached = vec![false; holders.len()];
        let mut open = vec![0];
        while let Some(k) = open.pop() {
            if k >= holders.len() || std::mem::replace(&mut reached[k], true) {
                continue;
            }
            open.extend((0..holders.len()).filter(|&j| {
                !reached[j]
                    && (holders[j].inside || holders[k].inside)
                    && self.run_together(&holders[j], &holders[k], p, tol)
            }));
        }
        reached.into_iter().all(|r| r)
    }

    /// Whether a face of one and a face of the other share an edge the two
    /// stay within `tol` of each other all the way to from `p`.
    fn run_together(&self, a: &Holder, b: &Holder, p: &Point3, tol: f64) -> bool {
        a.faces.iter().any(|&f| {
            b.faces.iter().filter(|&&g| g != f).any(|&g| {
                self.face_edges(f)
                    .into_iter()
                    .filter(|&e| self.faces_about(e).contains(&g))
                    .any(|e| self.lie_together_to(e, (f, g), p, tol))
            })
        })
    }

    /// Whether faces `f` and `g` stay within `tol` of each other from `p` to
    /// the nearest point of `edge`.
    fn lie_together_to(
        &self,
        edge: EdgeHandle,
        (f, g): (FaceHandle, FaceHandle),
        p: &Point3,
        tol: f64,
    ) -> bool {
        let surface = |f: FaceHandle| Some(&self.faces.get(f)?.surface.as_ref()?.geometry);
        let (Some(sf), Some(sg)) = (surface(f), surface(g)) else {
            return false;
        };
        let Some(c) = self.edges.get(edge).and_then(|e| e.curve.as_ref()) else {
            return false;
        };
        let (lo, hi) = (c.t_start.min(c.t_end), c.t_start.max(c.t_end));
        let t = WindowProjection::new(&c.geometry, lo, hi).closest(p);
        let way = c.geometry.point_at(t) - *p;
        (0..=BETWEEN).all(|k| {
            let q = *p + way * (k as f64 / BETWEEN as f64);
            let foot = |s: &crate::geometry::surface::SurfaceGeometry, q: &Point3| {
                s.closest_point(q).map(|(u, v)| s.point_at(u, v))
            };
            let on = foot(sf, &q);
            on.and_then(|on| Some(foot(sg, &on)?.distance_to(&on)))
                .is_some_and(|gap| gap <= tol)
        })
    }

    fn faces_about(&self, edge: EdgeHandle) -> BTreeSet<FaceHandle> {
        self.edge_fins(edge)
            .into_iter()
            .filter_map(|h| self.fin_face(h))
            .collect()
    }
}
