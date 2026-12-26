//! A face whose region falls into pieces at a pinch is several faces
//! (tangency design §6.2; foundations audit G3).
//!
//! A pinch use means a connected face region whose boundary passes
//! through one vertex twice: a hole touching the outer boundary, or two
//! holes touching. When instead the outer loop's two runs through the
//! vertex each wind like an outer boundary (two discs meeting at the
//! point, a bow tie), the region is not connected there and canonical
//! form makes it two faces on one surface. Pieces touching at two or
//! more vertices, carried as an outer and an inner loop, are parted by
//! [`BRep::part_face_at_loop`] (PK-1129); this is the one-vertex case,
//! which [`BRep::join_loops_sharing_vertices`] would otherwise leave as
//! one loop through the vertex twice.
//! [`BRep::split_face_at_pinch`] parts the loop at the vertex
//! ([`BRep::split_loop_at_vertex`]) and, where the parted run winds as
//! the kept one does in the face's chart, gives it a face of its own on
//! the same surface and sides, its holes re-homed to the piece holding
//! them; a run winding the other way is a hole, the region was
//! connected, and the loop is joined back unchanged. Counts: F + 1,
//! L + 1 (one face and one loop more; V, E unchanged), which corrects
//! the Euler–Poincaré sum a bow-tie face carried as one disc. A run
//! no wider in space than the body's linear tolerance bounds no area at
//! the resolution (PK-1131): its winding is roundoff and the split is
//! undecided. Runs sharing an edge (a slit the face lies on both sides
//! of, its fins one in each run) bound one connected region whatever
//! their windings, and the face is left as it is (tier scene 1842: a
//! sub-tolerance merge left slits in a tube's face, whose runs through
//! their ends were parted as pieces, a 6.5e-8 sliver among them, and
//! the union read contacts there).

use crate::geometry::surface::SurfaceEval as _;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, Face, FaceHandle, HalfEdgeHandle, VertexHandle};

use super::EulerError;

impl BRep {
    /// Split `face` at `vertex`, which its outer loop passes through
    /// twice, into two faces when the loop's two runs each bound a piece
    /// of the region; `Ok(None)` (the body unchanged) when one run is a
    /// hole of the other (a connected pinch use), the runs share an edge
    /// (a slit: connected across it), or a run turns at the vertex along
    /// one edge (a seam ending there: no sector of its own).
    ///
    /// # Errors
    ///
    /// [`EulerError::NotJoinable`] before anything changes when the
    /// outer loop does not pass through `vertex` twice, the face has no
    /// surface, or either run's winding cannot be read in the face's
    /// chart (a run round a pole, or a run bounding no area under
    /// `SignedUvArea::is_degenerate`), or either run is no wider in space
    /// than the body's linear tolerance, so the region's pieces are
    /// undecided.
    pub fn split_face_at_pinch(
        &mut self,
        face: FaceHandle,
        vertex: VertexHandle,
    ) -> Result<Option<FaceHandle>, EulerError> {
        Ok(self
            .split_face_at_pinch_keeping(face, vertex)?
            .map(|(piece, _)| piece))
    }

    /// [`BRep::split_face_at_pinch`], handing back the body as it was
    /// before a split it commits (the caller's rollback, at no copy of
    /// its own).
    fn split_face_at_pinch_keeping(
        &mut self,
        face: FaceHandle,
        vertex: VertexHandle,
    ) -> Result<Option<(FaceHandle, BRep)>, EulerError> {
        let decline = |reason: &str| EulerError::NotJoinable {
            face,
            reason: reason.into(),
        };
        let f = self.faces.get(face).ok_or(decline("no such face"))?.clone();
        let surface = f
            .surface
            .as_ref()
            .ok_or(decline("the face has no surface"))?
            .geometry
            .clone();
        let (faces_before, loops_before) = (self.faces.len(), self.loops.len());
        // The rules read off the runs' fins alone, before the body is
        // copied: most loops through a vertex twice are a seam's (a
        // cylinder's lateral loop), and a copy per boolean of every such
        // face made a cut cost with the body (PK-1329).
        if self
            .runs_through_twice(f.outer_loop, vertex)
            .is_some_and(|(a, b)| {
                self.run_is_spur_tip(&a, vertex)
                    || self.run_is_spur_tip(&b, vertex)
                    || !self.run_edges(&a).is_disjoint(&self.run_edges(&b))
            })
        {
            return Ok(None);
        }
        let mut work = self.clone();
        let parted = work.split_loop_at_vertex(face, f.outer_loop, vertex)?;
        let edges_of = |run| -> std::collections::BTreeSet<_> {
            work.loop_fins(run)
                .into_iter()
                .map(|h| work.half_edges[h].edge)
                .collect()
        };
        // A run turning at the vertex in and out along one edge (a seam
        // or slit ending there, both its fins in the run) holds no
        // sector there: the loop passes the vertex twice for the seam,
        // as a cylinder's lateral loop does its seam vertex, and the
        // face is connected across it (tier scene 11037: a ball's seam
        // steered through a tangent crossing).
        let spur_tip = |run| {
            let fins = work.loop_fins(run);
            (0..fins.len()).any(|i| {
                let (prev, next) = (fins[(i + fins.len() - 1) % fins.len()], fins[i]);
                work.half_edges[next].origin == vertex
                    && work.half_edges[prev].edge == work.half_edges[next].edge
            })
        };
        if spur_tip(f.outer_loop) || spur_tip(parted) {
            return Ok(None);
        }
        if !edges_of(f.outer_loop).is_disjoint(&edges_of(parted)) {
            // An edge with a fin in each run is a slit the face lies on
            // both sides of: the region is connected across it, one
            // piece, already canonical.
            return Ok(None);
        }
        let kept = work
            .loop_signed_uv_area(f.outer_loop, &surface)
            .map_err(|r| decline(&format!("the kept run's winding is unread: {r}")))?;
        let moved = work
            .loop_signed_uv_area(parted, &surface)
            .map_err(|r| decline(&format!("the parted run's winding is unread: {r}")))?;
        if kept.is_degenerate() || moved.is_degenerate() {
            // A run out and back along one path bounds no area: neither
            // a piece nor a hole, so the region's pieces are undecided.
            return Err(decline("a run through the vertex bounds no area"));
        }
        let reach = Tolerance::default().linear_reach();
        for run in [f.outer_loop, parted] {
            // A run no wider than the tolerance bounds no area at the
            // resolution (PK-1131): its chart winding is roundoff.
            let width = work
                .run_width_in_space(run, &surface)
                .map_err(|r| decline(&format!("a run's samples are unread: {r}")))?;
            if width <= reach {
                return Err(decline(
                    "a run through the vertex is thinner than the tolerance",
                ));
            }
        }
        if kept.signed * moved.signed <= 0.0 {
            // A hole touching the outer boundary: connected, already
            // canonical as one loop through the vertex twice.
            return Ok(None);
        }
        // Two pieces: the parted run is the outer loop of a face of its
        // own on the same surface, sides and tolerance.
        if let Some(owner) = work.faces.get_mut(face) {
            owner.inner_loops.retain(|&l| l != parted);
        }
        let piece = work.faces.insert(Face {
            outer_loop: parted,
            inner_loops: Vec::new(),
            back: f.back,
            front: f.front,
            surface: f.surface.clone(),
            name: None,
            tolerance: f.tolerance,
            role: f.role,
        });
        work.split_from(piece, face);
        work.loops.at(parted).face = piece;
        work.rehome_inner_loops_after_split(face, piece);
        if work.faces.len() != faces_before + 1 || work.loops.len() != loops_before + 1 {
            return Err(decline("the split did not move the counts by F + 1, L + 1"));
        }
        let before = std::mem::replace(self, work);
        Ok(Some((piece, before)))
    }

    /// Split every face whose outer loop passes through a vertex twice
    /// into its pieces where they are pieces (canonical form after
    /// [`BRep::join_loops_sharing_vertices`]); returns the faces made.
    ///
    /// Decided a vertex at a time, all or nothing: a loop through a
    /// vertex twice turns there by cross corners, and its split turns by
    /// its pieces' own, so splitting one face at a vertex and leaving
    /// another whose pieces are undecided would mix the two and break
    /// the vertex's fan (a tangent crossing's common, both faces bow
    /// ties: the ball's parted and the frustum's unread left one face,
    /// and the vertex read as a contact, tier scene 11037). Where any
    /// face's pieces at a vertex are undecided, no face there changes. A
    /// shell the splits leave in pieces is parted into theirs.
    pub fn split_faces_at_pinches(&mut self) -> usize {
        let mut made = 0;
        let mut seen = popkern_math::hash::FastHashSet::default();
        while let Some(vertex) = self
            .faces
            .keys()
            .flat_map(|f| self.outer_loop_vertices_twice(f))
            .find(|v| !seen.contains(v))
        {
            seen.insert(vertex);
            // The body before this vertex's first split: each split
            // commits on its own and hands back what it replaced.
            let mut before: Option<BRep> = None;
            let mut parted = 0;
            let mut work: Vec<FaceHandle> = self
                .faces
                .keys()
                .filter(|&f| self.outer_loop_vertices_twice(f).contains(&vertex))
                .collect();
            while let Some(face) = work.pop() {
                if !self.outer_loop_vertices_twice(face).contains(&vertex) {
                    continue;
                }
                match self.split_face_at_pinch_keeping(face, vertex) {
                    // A loop through the vertex three times leaves a
                    // run through it twice: read both again.
                    Ok(Some((piece, prior))) => {
                        before.get_or_insert(prior);
                        parted += 1;
                        work.extend([face, piece]);
                    }
                    // Connected there: canonical as it is.
                    Ok(None) => {}
                    Err(_) => {
                        if let Some(prior) = before.take() {
                            *self = prior;
                        }
                        parted = 0;
                        break;
                    }
                }
            }
            made += parted;
        }
        if made > 0 {
            self.part_disconnected_shells();
        }
        made
    }

    /// The mean width in space of the region `run` bounds: twice its
    /// vector area over its perimeter, from its pcurve samples on
    /// `surface` (a sliver run's width is its thickness; a run round
    /// no area reads zero).
    fn run_width_in_space(
        &self,
        run: crate::topology::LoopHandle,
        surface: &crate::geometry::surface::SurfaceGeometry,
    ) -> Result<f64, &'static str> {
        let mut points = Vec::new();
        for h in self.loop_fins(run) {
            for (u, v) in self.half_edge_uv_samples(h, surface)? {
                points.push(surface.point_at(u, v));
            }
        }
        let Some(&origin) = points.first() else {
            return Ok(0.0);
        };
        let mut area = crate::geometry::Vec3::new(0.0, 0.0, 0.0);
        let mut perimeter = 0.0;
        for (i, p) in points.iter().enumerate() {
            let q = points[(i + 1) % points.len()];
            area = area + (*p - origin).cross(&(q - origin)) * 0.5;
            perimeter += p.distance_to(&q);
        }
        Ok(if perimeter > 0.0 {
            2.0 * area.length() / perimeter
        } else {
            0.0
        })
    }

    /// The two runs `split_loop_at_vertex` would part `l` into at
    /// `vertex`, read without changing it: the fins from each leaving
    /// fin up to the other; `None` unless the loop leaves the vertex
    /// exactly twice.
    fn runs_through_twice(
        &self,
        l: crate::topology::LoopHandle,
        vertex: VertexHandle,
    ) -> Option<(Vec<HalfEdgeHandle>, Vec<HalfEdgeHandle>)> {
        let fins = self.loop_fins(l);
        let at: Vec<usize> = (0..fins.len())
            .filter(|&i| self.half_edges[fins[i]].origin == vertex)
            .collect();
        let [i, j] = at[..] else {
            return None;
        };
        Some((fins[i..j].to_vec(), [&fins[j..], &fins[..i]].concat()))
    }

    /// Whether the closed run `run` turns at `vertex` in and out along
    /// one edge (a seam or slit ending there).
    fn run_is_spur_tip(&self, run: &[HalfEdgeHandle], vertex: VertexHandle) -> bool {
        (0..run.len()).any(|i| {
            let (prev, next) = (run[(i + run.len() - 1) % run.len()], run[i]);
            self.half_edges[next].origin == vertex
                && self.half_edges[prev].edge == self.half_edges[next].edge
        })
    }

    /// The edges of `run`'s fins.
    fn run_edges(
        &self,
        run: &[HalfEdgeHandle],
    ) -> std::collections::BTreeSet<crate::topology::EdgeHandle> {
        run.iter().map(|&h| self.half_edges[h].edge).collect()
    }

    /// The vertices the outer loop of `face` passes through twice, in
    /// loop order.
    fn outer_loop_vertices_twice(&self, face: FaceHandle) -> Vec<VertexHandle> {
        let Some(outer) = self.faces.get(face).map(|f| f.outer_loop) else {
            return Vec::new();
        };
        let mut seen = popkern_math::hash::FastHashSet::default();
        let mut twice = Vec::new();
        for h in self.loop_fins(outer) {
            let v = self.half_edges[h].origin;
            if !seen.insert(v) && !twice.contains(&v) {
                twice.push(v);
            }
        }
        twice
    }
}

#[cfg(test)]
#[path = "pinch_face_split_tests.rs"]
mod tests;
