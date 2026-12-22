//! Gluing what coincides (PK-1072): vertices within the linear
//! tolerance of each other, then edges sharing both ends whose curves
//! coincide.
//!
//! A writer may put two pieces of one body in contact without sharing
//! the contact's entities (OpenCASCADE writes two cavities touching
//! along an edge with an edge and two vertices of its own each). In a
//! valid body nothing distinct coincides, so the glue does nothing
//! there; where pieces touch it makes the general body they are: one
//! vertex, one ring in radial order, the shells of a region meeting in
//! a new wedge joined.

use crate::tolerance::Tolerance;
use popkern_math::hash::FastHashMap as HashMap;
use std::collections::BTreeMap;

use super::EulerError;
use crate::topology::{BRep, EdgeHandle, VertexHandle};

/// What [`BRep::glue_coincident`] glued.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct CoincidentGlue {
    /// Vertices glued onto another.
    pub vertices: usize,
    /// Edges glued onto another.
    pub edges: usize,
}

impl BRep {
    /// Whether [`BRep::glue_coincident`] could change anything: two
    /// vertices within the linear tolerance (with its rounding
    /// allowance), or two edges between the same vertices. `false` reads
    /// the body as already glued, so a caller reading the glued topology
    /// need not copy it to glue (PK-1329: the copy per boolean made a cut
    /// cost with the body).
    pub fn may_glue_coincident(&self) -> bool {
        // Vertices swept along the axis they spread most along: a pair
        // within the reach lies within it on that axis, so each vertex is
        // compared with those after it until the axis passes its own by
        // more than the reach (no allocation per vertex; read on every
        // boolean's result).
        let rule = Tolerance::default();
        let reach = rule.linear_reach();
        let points: Vec<crate::geometry::Point3> =
            self.vertices.values().map(|d| d.position).collect();
        let along = |p: &crate::geometry::Point3, k: usize| [p.x, p.y, p.z][k];
        let spread = |k: usize| {
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    (lo.min(along(p, k)), hi.max(along(p, k)))
                });
            hi - lo
        };
        let axis = (0..3)
            .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
            .unwrap_or(0);
        let mut points = points;
        points.sort_unstable_by(|a, b| along(a, axis).total_cmp(&along(b, axis)));
        let vertices_meet = points.iter().enumerate().any(|(i, p)| {
            points[i + 1..]
                .iter()
                .take_while(|q| along(q, axis) - along(p, axis) <= reach)
                .any(|q| rule.within_linear(p.distance_to(q)))
        });
        if vertices_meet {
            return true;
        }
        // Edges with a face use, by their ends.
        let mut ends: Vec<(VertexHandle, VertexHandle)> = self
            .edges
            .keys()
            .filter(|&e| self.ring_summary(e).count > 0)
            .filter_map(|e| self.edge_vertices(e))
            .map(|(a, b)| if a < b { (a, b) } else { (b, a) })
            .collect();
        ends.sort_unstable();
        ends.windows(2).any(|w| w[0] == w[1])
    }

    /// Glue every vertex within the linear tolerance of another onto
    /// it, then every two edges sharing both ends whose curves coincide
    /// (edges between the same vertices along different curves stay
    /// apart). All or nothing: on an error the body is unchanged.
    ///
    /// # Errors
    ///
    /// The glue operators' declines (a ring whose order is undecided, a
    /// wedge between two regions).
    pub fn glue_coincident(&mut self) -> Result<CoincidentGlue, EulerError> {
        let mut work = self.clone();
        let mut out = CoincidentGlue::default();
        // Two vertices are one place within the linear tolerance with its
        // rounding allowance (`Tolerance::within_linear`, PK-1131): a
        // contact's two copies placed a tolerance apart by rounding
        // (1.0000003e-6, a touch beside a seam) were left unglued.
        let rule = Tolerance::default();
        let reach = rule.linear_reach();
        // Vertices, bucketed on a grid of the reach: a coincident pair
        // lies in one cell or a neighbouring one.
        let cell = |p: crate::geometry::Point3| {
            let k = |x: f64| (x / reach.max(1e-12)).floor() as i64;
            (k(p.x), k(p.y), k(p.z))
        };
        let mut grid: HashMap<(i64, i64, i64), Vec<VertexHandle>> = HashMap::default();
        for (v, data) in &work.vertices {
            grid.entry(cell(data.position)).or_default().push(v);
        }
        let keys: Vec<VertexHandle> = work.vertices.keys().collect();
        let mut alias: BTreeMap<VertexHandle, VertexHandle> = BTreeMap::new();
        for v in keys {
            if alias.contains_key(&v) || !work.vertices.contains_key(v) {
                continue;
            }
            let p = work.vertices[v].position;
            let (cx, cy, cz) = cell(p);
            let near: Vec<VertexHandle> = (-1..=1)
                .flat_map(|dx| (-1..=1).flat_map(move |dy| (-1..=1).map(move |dz| (dx, dy, dz))))
                .filter_map(|(dx, dy, dz)| grid.get(&(cx + dx, cy + dy, cz + dz)))
                .flatten()
                .copied()
                .filter(|&w| w != v && !alias.contains_key(&w))
                .collect();
            for w in near {
                let Some(q) = work.vertices.get(w).map(|d| d.position) else {
                    continue;
                };
                if rule.within_linear(p.distance_to(&q)) {
                    work.glue_vertices(v, w)?;
                    alias.insert(w, v);
                    out.vertices += 1;
                }
            }
        }
        // Edges, grouped by their end vertices.
        loop {
            let mut by_ends: HashMap<(VertexHandle, VertexHandle), Vec<EdgeHandle>> =
                HashMap::default();
            for e in work.edges.keys() {
                if work.radial_fins(e).is_empty() {
                    continue;
                }
                if let Some((a, b)) = work.edge_vertices(e) {
                    by_ends
                        .entry(if a < b { (a, b) } else { (b, a) })
                        .or_default()
                        .push(e);
                }
            }
            let mut glued = false;
            for edges in by_ends.values().filter(|g| g.len() > 1) {
                for (i, &keep) in edges.iter().enumerate() {
                    for &gone in &edges[i + 1..] {
                        match work.glue_edges(keep, gone) {
                            Ok(_) => {
                                out.edges += 1;
                                glued = true;
                            }
                            // Different curves between the same vertices.
                            Err(EulerError::NotCoincident { .. }) => continue,
                            Err(e) => return Err(e),
                        }
                        break;
                    }
                    if glued {
                        break;
                    }
                }
                if glued {
                    break;
                }
            }
            if !glued {
                break;
            }
        }
        *self = work;
        Ok(out)
    }
}

#[cfg(test)]
#[path = "coincident_tests.rs"]
mod tests;
