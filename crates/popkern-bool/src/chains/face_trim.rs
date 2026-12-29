//! What the chains read of one face: its boundary's edges, and the places
//! where they meet the surface of the face it is cut with.
//!
//! An intersection curve lies on both surfaces, so wherever it crosses a
//! face's boundary the boundary edge meets the other face's surface. Those
//! places are roots of a curve and a surface, solved for once a face pair,
//! and every curve of the pair reads them; none is looked for in a chart.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry, WindowProjection};
use popkern_core::geometry::intersection::SurfaceCurveIntersection;
use popkern_core::geometry::intersection::surface_curve::intersect_surface_curve_dense;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle};

use super::bulge::bulge;
use crate::clip::clip_edge_box::{box_distance, edge_box, edge_clear_of_plane};
use crate::intersect_edge_face_coincident::edge_lies_on_surface;
use crate::intersect_edge_face_window::face_window;

/// One edge of a face's boundary.
pub(super) struct TrimEdge {
    /// The edge.
    pub edge: EdgeHandle,
    curve: CurveGeometry,
    range: (f64, f64),
    extent: Aabb,
    /// Whether the whole edge lies on the other surface.
    pub on_other: bool,
}

/// A place where a face's boundary meets the other face's surface.
#[derive(Debug, Clone, Copy)]
pub(super) struct Meeting {
    /// The place.
    pub point: Point3,
    /// Whether it is a corner of the face, which holds for every edge there.
    pub corner: bool,
    /// Where the edge goes through the surface on either side of a touch: a
    /// bulge that never leaves it by the resolution is one place, its top.
    pub through: Option<[Point3; 2]>,
}

impl Meeting {
    pub fn at(point: Point3, corner: bool) -> Self {
        Self {
            point,
            corner,
            through: None,
        }
    }
}

/// A face's boundary as the chains of one face pair read it.
pub(super) struct FaceTrim {
    /// The boundary's edges, a seam's left out: a curve crossing one stays
    /// on the face.
    pub edges: Vec<TrimEdge>,
    /// The edges with the face on both sides, its seams.
    seams: Vec<TrimEdge>,
    /// Where they meet the other surface, inside the other face's box.
    pub meetings: Vec<Meeting>,
    /// Where the seams meet it. They cut no curve here; one that ends beside
    /// such a place ends on it ([`super::ends`]).
    pub seam_meetings: Vec<Meeting>,
}

impl FaceTrim {
    /// The boundary of `face` against `other`; `None` where either has no
    /// surface or box, or an edge can't be read.
    pub fn of(
        (brep, face): (&BRep, FaceHandle),
        (other_brep, other): (&BRep, FaceHandle),
        tolerance: &Tolerance,
    ) -> Option<Self> {
        let surface = &other_brep.faces.get(other)?.surface.as_ref()?.geometry;
        let near = other_brep.face_extent_box(other)?;
        let window = face_window(other_brep, other, surface, tolerance);
        let reach = tolerance.linear_reach();
        let mut trim = Self {
            edges: Vec::new(),
            seams: Vec::new(),
            meetings: Vec::new(),
            seam_meetings: Vec::new(),
        };
        for (edge, both_ways) in outline(brep, face)? {
            let mut read = TrimEdge::of(brep, edge)?;
            let (edges, meetings) = match both_ways {
                true => (&mut trim.seams, &mut trim.seam_meetings),
                false => (&mut trim.edges, &mut trim.meetings),
            };
            if read.extent.overlaps(&near, reach)
                && !edge_clear_of_plane(brep, edge, surface, reach)
            {
                read.meet(meetings, surface, (window.u, window.v), tolerance);
            }
            edges.push(read);
        }
        Some(trim)
    }

    /// The boundary's edge nearest `p` within `within`, and its point there.
    pub fn nearest(&self, p: &Point3, within: f64) -> Option<(&TrimEdge, Point3)> {
        nearest_of(&self.edges, p, within)
    }

    /// Whether an edge of the boundary runs from `p` to `q`, on it both, and
    /// lies on `other` within `reach` all the way: nothing tells the places
    /// it meets `other` at there apart.
    pub fn rests_between(
        &self,
        p: &Point3,
        q: &Point3,
        other: &SurfaceGeometry,
        reach: f64,
    ) -> bool {
        const STATIONS: usize = 8;
        let foot = |edge: &TrimEdge, p: &Point3| {
            let t = WindowProjection::new(&edge.curve, edge.range.0, edge.range.1).closest(p);
            (edge.curve.point_at(t).distance_to(p) <= reach).then_some(t)
        };
        self.edges.iter().any(|edge| {
            if box_distance(&edge.extent, p) > reach {
                return false;
            }
            let Some((a, b)) = foot(edge, p).zip(foot(edge, q)) else {
                return false;
            };
            (0..=STATIONS).all(|k| {
                let at = edge
                    .curve
                    .point_at(a + (b - a) * k as f64 / STATIONS as f64);
                let on = other.closest_point(&at);
                on.is_some_and(|(u, v)| other.point_at(u, v).distance_to(&at) <= reach)
            })
        })
    }

    /// Puts each touch of an edge with `other` that can't be told from one of
    /// `ends`, where the surfaces touch and curves end, at that end. Where two
    /// surfaces lie within rounding of each other an edge's own touch is
    /// solved for beside theirs, and curves that ended on a ball's pole were
    /// moved 7e-8 off it, onto no longitude of their own (corpus ST-V 8874).
    pub fn touch_at(&mut self, ends: &[Point3], other: &SurfaceGeometry, reach: f64) {
        let at = |m: &Meeting| -> Option<Point3> {
            // A corner is a place already, a bulge's top one of its own.
            if m.corner || m.through.is_some() {
                return None;
            }
            ends.iter()
                .filter(|p| self.rests_between(&m.point, p, other, reach))
                .min_by(|p, q| m.point.distance_to(p).total_cmp(&m.point.distance_to(q)))
                .copied()
        };
        let moved: Vec<Option<Point3>> = self.meetings.iter().map(at).collect();
        for (meeting, to) in self.meetings.iter_mut().zip(moved) {
            meeting.point = to.unwrap_or(meeting.point);
        }
    }

    /// Whether `p` stands within `reach` of a seam. Both its sides are the
    /// face, and a chart says so of neither: on the seam itself rounding
    /// answers.
    pub fn on_seam(&self, p: &Point3, reach: f64) -> bool {
        nearest_of(&self.seams, p, reach).is_some()
    }
}

/// The nearest of `edges` to `p` within `within`, and its point there.
fn nearest_of<'a>(
    edges: &'a [TrimEdge],
    p: &Point3,
    within: f64,
) -> Option<(&'a TrimEdge, Point3)> {
    let mut best: Option<(f64, &TrimEdge, Point3)> = None;
    for edge in edges {
        let limit = best.as_ref().map_or(within, |b| b.0);
        if box_distance(&edge.extent, p) > limit {
            continue;
        }
        let window = WindowProjection::new(&edge.curve, edge.range.0, edge.range.1);
        let foot = edge.curve.point_at(window.closest(p));
        let off = foot.distance_to(p);
        if off <= limit {
            best = Some((off, edge, foot));
        }
    }
    best.map(|(_, edge, foot)| (edge, foot))
}

impl TrimEdge {
    /// An edge without a curve is the segment between its vertices.
    fn of(brep: &BRep, edge: EdgeHandle) -> Option<Self> {
        let data = brep.edges.get(edge)?;
        let (curve, range) = match data.curve.as_ref() {
            Some(c) => (
                c.geometry.clone(),
                (c.t_start.min(c.t_end), c.t_start.max(c.t_end)),
            ),
            None => {
                let from = brep.half_edges.get(data.half_edge)?.origin;
                let to = brep.fin_end(data.half_edge)?;
                let origin = brep.vertices.get(from)?.position;
                let direction = brep.vertices.get(to)?.position - origin;
                (CurveGeometry::Line { origin, direction }, (0.0, 1.0))
            }
        };
        let extent = edge_box(brep, edge)
            .or_else(|| Aabb::from_points(&[curve.point_at(range.0), curve.point_at(range.1)]))?;
        Some(Self {
            edge,
            curve,
            range,
            extent,
            on_other: false,
        })
    }

    /// Reads into `meetings` where the edge meets `surface`.
    fn meet(
        &mut self,
        meetings: &mut Vec<Meeting>,
        surface: &SurfaceGeometry,
        (u, v): ((f64, f64), (f64, f64)),
        tolerance: &Tolerance,
    ) {
        let reach = tolerance.linear_reach();
        for t in [self.range.0, self.range.1] {
            let corner = self.curve.point_at(t);
            let on = surface
                .closest_point(&corner)
                .is_some_and(|(u, v)| surface.point_at(u, v).distance_to(&corner) <= reach);
            if on {
                add(meetings, Meeting::at(corner, true), reach);
            }
        }
        self.on_other = edge_lies_on_surface(&self.curve, self.range, surface, tolerance);
        if self.on_other {
            return;
        }
        let met = intersect_surface_curve_dense(surface, u, v, &self.curve, self.range, tolerance);
        for hit in met.into_iter().flat_map(|m| m.intersections) {
            match hit {
                SurfaceCurveIntersection::Point { t, .. } => {
                    let through = bulge(&self.curve, self.range, surface, (t, reach));
                    let top = Meeting::at(self.curve.point_at(t), false);
                    add(meetings, Meeting { through, ..top }, reach);
                }
                SurfaceCurveIntersection::Overlap { t_range } => {
                    for t in [t_range.0, t_range.1] {
                        add(meetings, Meeting::at(self.curve.point_at(t), false), reach);
                    }
                }
            }
        }
    }
}

/// Adds a place once; a corner stands for the places within `reach`.
fn add(meetings: &mut Vec<Meeting>, new: Meeting, reach: f64) {
    match meetings
        .iter_mut()
        .find(|m| m.point.distance_to(&new.point) <= reach)
    {
        Some(m) if new.corner && !m.corner => *m = new,
        Some(_) => {}
        None => meetings.push(new),
    }
}

/// The edges round `face`, each once, and whether one of its loops runs both
/// ways along it (a seam, a slit): the face is on both its sides, and does not
/// end there.
fn outline(brep: &BRep, face: FaceHandle) -> Option<Vec<(EdgeHandle, bool)>> {
    let data = brep.faces.get(face)?;
    let mut edges: Vec<(EdgeHandle, bool)> = Vec::new();
    for l in std::iter::once(data.outer_loop).chain(data.inner_loops.iter().copied()) {
        for fin in fins_round(brep, l)? {
            let he = brep.half_edges.get(fin)?;
            let mate = he.mate().and_then(|m| brep.half_edges.get(m));
            let both_ways = mate.is_some_and(|m| m.loop_ == he.loop_ && m.edge == he.edge);
            if edges.iter().all(|e| e.0 != he.edge) {
                edges.push((he.edge, both_ways));
            }
        }
    }
    Some(edges)
}

/// The fins of a loop; none for a loop that only names a vertex.
fn fins_round(brep: &BRep, l: popkern_core::topology::LoopHandle) -> Option<Vec<HalfEdgeHandle>> {
    let start = brep.loops.get(l)?.half_edge;
    let mut fins = Vec::new();
    let mut fin = start;
    while let Some(he) = brep.half_edges.get(fin) {
        fins.push(fin);
        fin = he.next;
        if fin == start || fins.len() > brep.half_edges.len() {
            break;
        }
    }
    Some(fins)
}
