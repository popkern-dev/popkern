//! Seams for a face that is a whole closed surface.
//!
//! A STEP writer may bound a whole ball or ring torus by nothing, or by
//! a vertex loop alone: a face with no edges. The kernel's own closed
//! faces carry the seams their chart needs (`BRep::sphere`: the prime
//! meridian, used twice), and everything that walks a face's loop reads
//! them. This operator gives an edgeless face those seams.
//!
//! - Sphere: V + 2, E + 1 (the meridian at the chart's ends in u).
//! - Ring torus: V + 1, E + 2 (the circles at the chart's ends in u and
//!   in v, meeting at one vertex).
//!
//! The face gains its outer loop; its surface, orientation, name and
//! shell do not change, and no other entity is touched. The loop winds
//! as the face's orientation flag says, so the
//! material stays on the side it was. It declines, the body unchanged,
//! when the face already has a boundary, its surface is not a sphere or
//! a ring torus, or a vertex loop of the face stands on a seam.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use popkern_math::PortableMath;

use crate::error::CoreError;
use crate::geometry::analytic_curves::circle_basis;
use crate::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge, closest_point_on_curve};
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{NurbsCurve, Point3, Vec3};
use crate::topology::{
    BRep, Edge, EdgeHandle, FaceHandle, HalfEdge, HalfEdgeHandle, Loop, LoopHandle, RadialLinks,
    Vertex, VertexHandle,
};

/// A chart point.
type Uv = (f64, f64);

/// One seam: its curve and the vertices at its ends (by index).
struct Seam {
    curve: CurveOnEdge,
    ends: (usize, usize),
}

/// One fin of the new loop: its seam, whether it runs the seam's way,
/// and its chart segment.
type SeamUse = (usize, bool, Uv, Uv);

impl BRep {
    /// Whether `face` is a whole closed surface with no edge bounding it.
    pub fn is_edgeless_face(&self, face: FaceHandle) -> bool {
        self.faces.get(face).is_some_and(|f| {
            f.inner_loops.is_empty()
                && self
                    .loops
                    .get(f.outer_loop)
                    .is_none_or(|l| !self.half_edges.contains_key(l.half_edge))
        })
    }

    /// Give an edgeless sphere or ring torus face its chart's seams
    /// (see the module docs). Returns the new edges.
    ///
    /// # Errors
    ///
    /// [`CoreError::PreconditionFailed`] when the face has a boundary,
    /// lies on another surface, or holds a vertex loop on a seam;
    /// [`CoreError::InvalidHandle`] for an unknown face.
    pub fn seam_whole_face(&mut self, face: FaceHandle) -> Result<Vec<EdgeHandle>, CoreError> {
        let data = self
            .faces
            .get(face)
            .ok_or_else(|| CoreError::InvalidHandle(format!("unknown {face:?}")))?;
        let decline = |why: &str| Err(CoreError::PreconditionFailed(format!("{face:?} {why}")));
        if !self.is_edgeless_face(face) {
            return decline("already has a boundary");
        }
        let Some(surface) = data.surface.clone() else {
            return decline("has no surface");
        };
        let flag = surface.orientation;
        let (points, seams, uses) = match &surface.geometry {
            s @ SurfaceGeometry::Sphere { .. } => sphere_seam(s, flag),
            s @ SurfaceGeometry::Torus {
                axis,
                major_radius,
                minor_radius,
                ..
            } if minor_radius < major_radius => torus_seams(s, *axis, flag),
            _ => return decline("is on neither a sphere nor a ring torus"),
        };
        for l in self.face_vertex_loops(face) {
            let held = self.loops[l]
                .vertex
                .and_then(|v| Some((self.vertices.get(v)?.position, self.vertex_tolerance(v))));
            if let Some((p, reach)) = held
                && seams.iter().any(|s| distance(&s.curve, &p) <= reach)
            {
                return decline("holds a vertex loop on its seam");
            }
        }
        Ok(self.insert_seams(face, &points, seams, &uses))
    }

    /// Insert the vertices, seams and their loop. Infallible: every
    /// precondition was checked.
    fn insert_seams(
        &mut self,
        face: FaceHandle,
        points: &[Point3],
        seams: Vec<Seam>,
        uses: &[SeamUse],
    ) -> Vec<EdgeHandle> {
        let vertices: Vec<VertexHandle> = points
            .iter()
            .map(|&position| {
                self.vertices.insert(Vertex {
                    position,
                    outgoing: Default::default(),
                    name: None,
                    tolerance: None,
                })
            })
            .collect();
        let stale = self.faces[face].outer_loop;
        self.loops.remove(stale);
        let loop_: LoopHandle = self.loops.insert(Loop {
            half_edge: Default::default(),
            face,
            vertex: None,
        });
        self.faces.at(face).outer_loop = loop_;
        let edges: Vec<EdgeHandle> = seams
            .iter()
            .map(|_| {
                self.insert_edge_tracked(Edge {
                    half_edge: Default::default(),
                    curve: None,
                    name: None,
                    tolerance: None,
                    canonical: Default::default(),
                    role: Default::default(),
                })
            })
            .collect();
        let fins: Vec<HalfEdgeHandle> = uses
            .iter()
            .map(|&(k, along, _, _)| {
                let (a, b) = seams[k].ends;
                self.half_edges.insert(HalfEdge {
                    origin: vertices[if along { a } else { b }],
                    ring: RadialLinks::alone(),
                    next: Default::default(),
                    prev: Default::default(),
                    edge: edges[k],
                    loop_,
                    pcurve: None,
                })
            })
            .collect();
        let n = fins.len();
        for (i, (&fin, &(k, along, from, to))) in fins.iter().zip(uses).enumerate() {
            self.half_edges.at(fin).next = fins[(i + 1) % n];
            self.half_edges.at(fin).prev = fins[(i + n - 1) % n];
            if let Some(j) = (0..n).find(|&j| j != i && uses[j].0 == k) {
                self.half_edges.at(fin).set_mate(fins[j]);
            }
            if along {
                self.edges.at(edges[k]).half_edge = fin;
            }
            let origin = self.half_edges[fin].origin;
            self.vertices.at(origin).outgoing = fin;
            self.set_fin_pcurve(fin, Some(Pcurve::linear(from, to, 0.0, 1.0)));
        }
        self.loops.at(loop_).half_edge = fins[0];
        for (&edge, seam) in edges.iter().zip(seams) {
            self.set_edge_curve(edge, Some(seam.curve));
        }
        edges
    }
}

/// The meridian at the chart's ends in u, from the south pole (v = π)
/// to the north (v = 0), exact.
fn sphere_seam(s: &SurfaceGeometry, flag: bool) -> (Vec<Point3>, Vec<Seam>, Vec<SeamUse>) {
    let (north, east, south) = (
        s.point_at(0.0, 0.0),
        s.point_at(0.0, FRAC_PI_2),
        s.point_at(0.0, PI),
    );
    let centre = north + (south - north) * 0.5;
    let out = east - centre;
    let w = FRAC_1_SQRT_2;
    let curve = CurveOnEdge {
        geometry: CurveGeometry::Nurbs(NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            control_points: vec![south, south + out, east, north + out, north],
            weights: vec![1.0, w, 1.0, w, 1.0],
        }),
        t_start: 0.0,
        t_end: 1.0,
    };
    // A sphere's chart normal (v the colatitude) points into the ball,
    // so its unflagged face winds its chart the positive way.
    let (up, down) = if flag { (TAU, 0.0) } else { (0.0, TAU) };
    let uses = vec![
        (0, true, (up, PI), (up, 0.0)),
        (0, false, (down, 0.0), (down, PI)),
    ];
    let seam = Seam {
        curve,
        ends: (0, 1),
    };
    (vec![south, north], vec![seam], uses)
}

/// The circles at the chart's ends in v (round the axis) and in u
/// (round the tube), meeting at the chart's corner.
fn torus_seams(
    s: &SurfaceGeometry,
    axis: Vec3,
    flag: bool,
) -> (Vec<Point3>, Vec<Seam>, Vec<SeamUse>) {
    let corner = s.point_at(0.0, 0.0);
    let round_axis = seam_circle(
        corner,
        s.point_at(PI, 0.0),
        axis,
        s.point_at(FRAC_PI_2, 0.0),
    );
    let across = s.point_at(0.0, PI);
    let quarter = s.point_at(0.0, FRAC_PI_2);
    let normal = (corner - across).cross(&(quarter - across));
    let round_tube = seam_circle(corner, across, normal, quarter);
    let seam = |curve| Seam {
        curve,
        ends: (0, 0),
    };
    // The flagged face winds its chart the positive way round.
    let mut uses = vec![
        (0, true, (0.0, 0.0), (TAU, 0.0)),
        (1, true, (TAU, 0.0), (TAU, TAU)),
        (0, false, (TAU, TAU), (0.0, TAU)),
        (1, false, (0.0, TAU), (0.0, 0.0)),
    ];
    if !flag {
        uses.reverse();
        for (_, along, from, to) in &mut uses {
            *along = !*along;
            std::mem::swap(from, to);
        }
    }
    (vec![corner], vec![seam(round_axis), seam(round_tube)], uses)
}

/// The whole circle with diameter `from`..`across`, starting at `from`
/// and passing `quarter` a quarter turn on.
fn seam_circle(from: Point3, across: Point3, normal: Vec3, quarter: Point3) -> CurveOnEdge {
    let center = from + (across - from) * 0.5;
    let arm = from - center;
    let normal = normal.normalized().unwrap_or(normal);
    // Run the circle toward `quarter`.
    let normal = if normal.cross(&arm).dot(&(quarter - center)) < 0.0 {
        normal * -1.0
    } else {
        normal
    };
    let (bu, bv) = circle_basis(normal);
    let start = arm.dot(&bv).patan2(arm.dot(&bu));
    CurveOnEdge {
        geometry: CurveGeometry::Circle {
            center,
            normal,
            radius: arm.length(),
        },
        t_start: start,
        t_end: start + TAU,
    }
}

/// A point's distance from a seam's curve.
fn distance(curve: &CurveOnEdge, p: &Point3) -> f64 {
    closest_point_on_curve(&curve.geometry, p)
        .map_or(f64::INFINITY, |t| curve.geometry.point_at(t).distance_to(p))
}

#[cfg(test)]
#[path = "seam_whole_face_tests.rs"]
mod seam_whole_face_tests;
