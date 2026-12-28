//! How wide a face is, and which kind of sliver that makes it.

use std::borrow::Cow;

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval as _, WindowProjection};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdge, HalfEdgeHandle, LoopHandle};
use slotmap::SecondaryMap;

use super::{Sliver, SliverKind};

/// Points read along an edge, its ends included.
const STATIONS: usize = 9;

/// A sliver is no wider than this part of the least face beside it: in a
/// part a few resolutions across, a face a resolution wide is meant.
const PART_OF_NEIGHBOUR: f64 = 0.1;

/// `edge`'s points at even parameters, its ends among them.
fn stations_of(brep: &BRep, edge: EdgeHandle) -> Vec<Point3> {
    let Some(curve) = brep.edges.get(edge).and_then(|e| e.curve.as_ref()) else {
        // An edge with no curve runs straight between its ends.
        let ends = brep.edge_vertices(edge);
        return ends.map_or_else(Vec::new, |(a, b)| {
            vec![brep.vertices[a].position, brep.vertices[b].position]
        });
    };
    let (t0, t1) = (curve.t_start, curve.t_end);
    (0..STATIONS)
        .map(|k| t0 + (t1 - t0) * k as f64 / (STATIONS - 1) as f64)
        .map(|t| curve.geometry.point_at(t))
        .collect()
}

fn farthest_from(from: Option<&Point3>, points: &[Point3]) -> f64 {
    from.map_or(0.0, |p| {
        points.iter().map(|q| q.distance_to(p)).fold(0.0, f64::max)
    })
}

/// A body with its edges' points read once.
pub(super) struct Measured<'a> {
    brep: &'a BRep,
    stations: SecondaryMap<EdgeHandle, Vec<Point3>>,
}

/// The point of `edge` nearest `p`.
pub(super) fn foot_on(brep: &BRep, edge: EdgeHandle, p: &Point3) -> Point3 {
    match brep.edges.get(edge).and_then(|e| e.curve.as_ref()) {
        Some(c) => {
            let foot = WindowProjection::new(&c.geometry, c.t_start, c.t_end).closest(p);
            c.geometry.point_at(foot)
        }
        None => match stations_of(brep, edge)[..] {
            [a, b] => {
                let along = b - a;
                let t = (*p - a).dot(&along) / along.dot(&along).max(f64::MIN_POSITIVE);
                a + along * t.clamp(0.0, 1.0)
            }
            _ => Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        },
    }
}

impl<'a> Measured<'a> {
    /// `brep`, the edges of `faces` read.
    pub(super) fn of(brep: &'a BRep, faces: &[FaceHandle]) -> Self {
        let mut stations = SecondaryMap::new();
        for edge in faces.iter().flat_map(|&f| brep.face_edges(f)) {
            if !stations.contains_key(edge) {
                stations.insert(edge, stations_of(brep, edge));
            }
        }
        Self { brep, stations }
    }

    fn stations(&self, edge: EdgeHandle) -> Cow<'_, [Point3]> {
        match self.stations.get(edge) {
            Some(read) => Cow::Borrowed(read),
            None => Cow::Owned(stations_of(self.brep, edge)),
        }
    }

    /// How far `edge` reaches from its start.
    fn reach_of(&self, edge: EdgeHandle) -> f64 {
        let points = self.stations(edge);
        farthest_from(points.first(), &points)
    }

    /// The distance from `p` to the nearest of `edges`, past `limit` told no
    /// closer than that it is past.
    fn distance_to(&self, edges: &[EdgeHandle], p: &Point3, limit: f64) -> f64 {
        let to = |&e: &EdgeHandle| {
            let points = self.stations(e);
            let steps = points.windows(2).map(|w| w[0].distance_to(&w[1]));
            let nearest = points.iter().map(|q| q.distance_to(p));
            let nearest = nearest.fold(f64::INFINITY, f64::min);
            // No place of an edge stands farther from both stations round it
            // than they stand apart, or twice that where it bends.
            let least = nearest - 2.0 * steps.fold(0.0, f64::max);
            if least > limit {
                return least;
            }
            foot_on(self.brep, e, p).distance_to(p)
        };
        edges.iter().map(to).fold(f64::INFINITY, f64::min)
    }

    /// How far the points of `one` stand from `other` at most, stopping at the
    /// first past `limit`.
    fn apart(&self, one: &[EdgeHandle], other: &[EdgeHandle], limit: f64) -> Option<f64> {
        let mut widest = 0.0_f64;
        for &edge in one {
            for p in self.stations(edge).iter() {
                let off = self.distance_to(other, p, limit);
                if off > limit {
                    return None;
                }
                widest = widest.max(off);
            }
        }
        Some(widest)
    }

    /// The limit for a sliver of `edges` beside `faces`: `reach`, and no more
    /// than a part of how far the least of them stands out from it. One no
    /// wider than `reach` is a sliver too, and no measure of the part.
    fn limit_beside(&self, edges: &[EdgeHandle], faces: &[FaceHandle], reach: f64) -> f64 {
        let enough = reach / PART_OF_NEIGHBOUR;
        let stands_out = |&f: &FaceHandle| {
            let mut most = 0.0_f64;
            for edge in self.brep.face_edges(f) {
                for p in self.stations(edge).iter() {
                    most = most.max(self.distance_to(edges, p, enough));
                    if most > enough {
                        return most;
                    }
                }
            }
            most
        };
        let parts = faces.iter().map(stands_out).filter(|&w| w > reach);
        PART_OF_NEIGHBOUR * parts.fold(enough, f64::min)
    }

    /// The limit for the short edge `edge`, by the edges it meets as
    /// [`Self::limit_beside`] is by faces.
    fn limit_at_ends(&self, edge: EdgeHandle, reach: f64) -> f64 {
        let ends = self.brep.edge_vertices(edge);
        let meets = |h: &HalfEdge| {
            ends.is_some_and(|(a, b)| h.origin == a || h.origin == b) && h.edge != edge
        };
        let met = self.brep.half_edges.values().filter(|h| meets(h));
        let parts = met.map(|h| self.reach_of(h.edge)).filter(|&l| l > reach);
        PART_OF_NEIGHBOUR * parts.fold(reach / PART_OF_NEIGHBOUR, f64::min)
    }

    /// `face` as a sliver, if it is one.
    pub(super) fn sliver_face(&self, face: FaceHandle, tolerance: &Tolerance) -> Option<Sliver> {
        let reach = tolerance.linear_reach();
        let data = self.brep.faces.get(face)?;
        let outer = loop_edges(self.brep, data.outer_loop);
        let first = *self.stations(*outer.first()?).first()?;
        let sliver = |kind, width| {
            Some(Sliver {
                face,
                kind,
                width,
                at: first,
            })
        };
        let round = || neighbours(self.brep, face);
        let beside = || self.limit_beside(&self.brep.face_edges(face), &round(), reach);

        // The longest edge is looked at first: most faces are told by it.
        let reaches: Vec<f64> = outer.iter().map(|&e| self.reach_of(e)).collect();
        let longest = (0..outer.len()).max_by(|&a, &b| reaches[a].total_cmp(&reaches[b]))?;
        if reaches[longest] <= reach {
            let far = |&e: &EdgeHandle| farthest_from(Some(&first), &self.stations(e));
            let width = outer.iter().map(far).fold(0.0, f64::max);
            if width <= reach {
                return (width <= beside())
                    .then(|| sliver(SliverKind::Thin, width))
                    .flatten();
            }
        }
        let (kind, one, other) = match data.inner_loops[..] {
            [] => {
                let middle = *self.stations(outer[longest]).get(STATIONS / 2)?;
                let rest = outer.iter().copied().filter(|&e| e != outer[longest]);
                if self.distance_to(&rest.collect::<Vec<_>>(), &middle, reach) > reach {
                    return None;
                }
                let (one, other) = sides(self.brep, data.outer_loop)?;
                (SliverKind::LongEdge, one, other)
            }
            [inner] => (SliverKind::Ring, outer, loop_edges(self.brep, inner)),
            // Bands between three loops or more have no one cure, and two loops
            // of them touch before it is thin all over.
            _ => return None,
        };
        let there = self.apart(&one, &other, reach)?;
        let width = there.max(self.apart(&other, &one, reach)?);
        if width > beside() {
            return None;
        }
        sliver(kind, width)
    }

    /// `edge` as a short edge between two vertices, if it is one and no face of
    /// `slivers` has it: a sliver's ends go with the sliver.
    pub(super) fn short_edge(
        &self,
        edge: EdgeHandle,
        slivers: &[FaceHandle],
        tolerance: &Tolerance,
    ) -> Option<Sliver> {
        let (from, to) = self.brep.edge_vertices(edge)?;
        let width = self.reach_of(edge);
        let reach = tolerance.linear_reach();
        if from == to || width > reach {
            return None;
        }
        let fins = self.brep.edge_fins(edge);
        let faces: Vec<FaceHandle> = fins.iter().filter_map(|&h| self.brep.fin_face(h)).collect();
        if faces.iter().any(|f| slivers.contains(f)) {
            return None;
        }
        let at = self.brep.vertices[from].position;
        (width <= self.limit_at_ends(edge, reach)).then_some(Sliver {
            face: *faces.first()?,
            kind: SliverKind::ShortEdge(edge),
            width,
            at,
        })
    }
}

/// The faces across `face`'s edges, once each and without `face`.
pub(super) fn neighbours(brep: &BRep, face: FaceHandle) -> Vec<FaceHandle> {
    let across = |h: HalfEdgeHandle| brep.half_edges[h].mate().and_then(|m| brep.fin_face(m));
    let mut out: Vec<FaceHandle> = brep
        .face_fins(face)
        .into_iter()
        .filter_map(across)
        .collect();
    out.sort_unstable();
    out.dedup();
    out.retain(|&f| f != face);
    out
}

/// The edges of `loop_`'s fins, in order.
fn loop_edges(brep: &BRep, loop_: LoopHandle) -> Vec<EdgeHandle> {
    let fins = brep.loop_cycle(loop_);
    fins.into_iter().map(|h| brep.half_edges[h].edge).collect()
}

/// The two sides of a loop that runs out and back: its edges from the one of
/// its two farthest vertices to the other, and back.
fn sides(brep: &BRep, loop_: LoopHandle) -> Option<(Vec<EdgeHandle>, Vec<EdgeHandle>)> {
    let (from, to) = tips(brep, &brep.loop_cycle(loop_))?;
    let edges = loop_edges(brep, loop_);
    let mut other = edges[to..].to_vec();
    other.extend_from_slice(&edges[..from]);
    Some((edges[from..to].to_vec(), other))
}

/// The places in `fins` of the two that leave the vertices farthest apart.
pub(super) fn tips(brep: &BRep, fins: &[HalfEdgeHandle]) -> Option<(usize, usize)> {
    let at = |k: usize| brep.vertices[brep.half_edges[fins[k]].origin].position;
    let pairs = (0..fins.len()).flat_map(|i| (i + 1..fins.len()).map(move |j| (i, j)));
    pairs.max_by(|a, b| {
        let span = |&(i, j): &(usize, usize)| at(i).distance_to(&at(j));
        span(a).total_cmp(&span(b))
    })
}
