//! The edit journal: every write to a fin's pcurve or origin, an edge's
//! curve or a vertex's position is stamped where it happens, so an
//! operation reads what it changed instead of guessing or diffing
//! (PK-1394; ACIS keeps bulletin boards below its API, Parasolid tracks
//! entities for local checking).
//!
//! Stamps live in side tables on the body, not in the entities: reads
//! stay plain field reads, and no struct literal changes. A mark records
//! the epoch and the live entities; [`BRep::changes_since`] reads every
//! entity stamped after it, every entity created after it, and none
//! carried in unchanged ([`BRep::journal_carry_edge`]). The journal is
//! not model state: it is not serialized and a clone carries it.
//!
//! `structural_geometry_writers` forbids writes outside this module's
//! setters; in builds with debug assertions a mark also keeps the values,
//! and `changes_since` panics on a value that changed without a stamp
//! (a write the scan could not see), unless the `EditJournalShadow`
//! mechanism is disabled.

use std::collections::BTreeSet;

use popkern_math::hash::FastHashSet;
use slotmap::SecondaryMap;

use crate::geometry::Point3;
use crate::geometry::curve::CurveOnEdge;
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::SurfaceOnFace;
use crate::topology::entity_history::Origin;
use crate::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, VertexHandle};

/// The stamps of a body's geometry writes (see the module docs).
#[derive(Debug, Clone)]
pub struct EditJournal {
    /// The body's identity: a fresh body gets a new one, a clone keeps
    /// it, so a mark is only read against the body (or a clone of the
    /// body) it was taken on.
    body: u64,
    /// Writes are stamped with the current epoch; a mark advances it.
    epoch: u64,
    fins: SecondaryMap<HalfEdgeHandle, u64>,
    curves: SecondaryMap<EdgeHandle, u64>,
    positions: SecondaryMap<VertexHandle, u64>,
    surfaces: SecondaryMap<FaceHandle, u64>,
    /// Entities carried in unchanged, at the epoch of the carry: not new.
    carried_fins: SecondaryMap<HalfEdgeHandle, u64>,
    carried_edges: SecondaryMap<EdgeHandle, u64>,
    carried_vertices: SecondaryMap<VertexHandle, u64>,
    carried_faces: SecondaryMap<FaceHandle, u64>,
}

impl Default for EditJournal {
    fn default() -> Self {
        static NEXT_BODY: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);
        Self {
            body: NEXT_BODY.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            epoch: 0,
            fins: SecondaryMap::new(),
            curves: SecondaryMap::new(),
            positions: SecondaryMap::new(),
            surfaces: SecondaryMap::new(),
            carried_fins: SecondaryMap::new(),
            carried_edges: SecondaryMap::new(),
            carried_vertices: SecondaryMap::new(),
            carried_faces: SecondaryMap::new(),
        }
    }
}

/// A point in a body's edit history (opaque): [`BRep::changes_since`]
/// reads what changed after it.
#[derive(Debug, Clone)]
pub struct JournalMark {
    body: u64,
    epoch: u64,
    faces: FastHashSet<FaceHandle>,
    vertices: FastHashSet<VertexHandle>,
    edges: FastHashSet<EdgeHandle>,
    fins: FastHashSet<HalfEdgeHandle>,
    shadow: Option<super::edit_journal_shadow::Shadow>,
}

/// What changed in a body since a mark.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Changes {
    /// Vertices whose position was written.
    pub moved_vertices: BTreeSet<VertexHandle>,
    /// Edges whose curve was written.
    pub curves: BTreeSet<EdgeHandle>,
    /// Fins whose pcurve or origin was written.
    pub fins: BTreeSet<HalfEdgeHandle>,
    /// Faces whose surface was written (every fin on them may have moved
    /// off it).
    pub surfaces: BTreeSet<FaceHandle>,
    /// Vertices created (and not carried in).
    pub new_vertices: BTreeSet<VertexHandle>,
    /// Edges created (and not carried in).
    pub new_edges: BTreeSet<EdgeHandle>,
    /// Fins created (and not carried in).
    pub new_fins: BTreeSet<HalfEdgeHandle>,
    /// Faces created (and not carried in): every fin on them is on a
    /// surface it was not checked against.
    pub new_faces: BTreeSet<FaceHandle>,
    /// The mark was taken on another body: everything is new.
    pub other_body: bool,
}

impl Changes {
    /// Whether nothing changed.
    pub fn is_empty(&self) -> bool {
        self.moved_vertices.is_empty()
            && self.curves.is_empty()
            && self.fins.is_empty()
            && self.surfaces.is_empty()
            && self.new_vertices.is_empty()
            && self.new_edges.is_empty()
            && self.new_fins.is_empty()
            && self.new_faces.is_empty()
            && !self.other_body
    }

    /// The live edges whose consistency with their neighbours may have
    /// changed: new, their curve or a fin's pcurve or origin written, a
    /// fin new, a fin's face's surface written, or an end vertex moved or
    /// new.
    pub fn edges(&self, brep: &BRep) -> BTreeSet<EdgeHandle> {
        if self.other_body {
            return brep.edges.keys().collect();
        }
        let mut out: BTreeSet<EdgeHandle> = self
            .new_edges
            .iter()
            .chain(&self.curves)
            .copied()
            .filter(|&e| brep.edges.contains_key(e))
            .collect();
        for &h in self.fins.iter().chain(&self.new_fins) {
            if let Some(he) = brep.half_edges.get(h)
                && brep.edges.contains_key(he.edge)
            {
                out.insert(he.edge);
            }
        }
        for &f in self.surfaces.iter().chain(&self.new_faces) {
            let Some(face) = brep.faces.get(f) else {
                continue;
            };
            for &lh in std::iter::once(&face.outer_loop).chain(&face.inner_loops) {
                let Some(first) = brep.loops.get(lh).map(|l| l.half_edge) else {
                    continue;
                };
                let mut h = first;
                for _ in 0..=brep.half_edges.len() {
                    let Some(he) = brep.half_edges.get(h) else {
                        break;
                    };
                    if brep.edges.contains_key(he.edge) {
                        out.insert(he.edge);
                    }
                    h = he.next;
                    if h == first {
                        break;
                    }
                }
            }
        }
        let ends_changed: FastHashSet<VertexHandle> = self
            .moved_vertices
            .iter()
            .chain(&self.new_vertices)
            .copied()
            .collect();
        if !ends_changed.is_empty() {
            for he in brep.half_edges.values() {
                if ends_changed.contains(&he.origin) && brep.edges.contains_key(he.edge) {
                    out.insert(he.edge);
                }
            }
        }
        out
    }
}

impl EditJournal {
    fn stamp(&self) -> u64 {
        self.epoch + 1
    }
}

/// Whether a face given `new` in place of `old` is another face: what was
/// said of where it came from no longer stands. A face without a surface
/// (being built) or turned over is still the same one.
fn lies_elsewhere(old: Option<&SurfaceOnFace>, new: Option<&SurfaceOnFace>) -> bool {
    matches!((old, new), (Some(old), Some(new)) if old.geometry != new.geometry)
}

impl BRep {
    /// Mark the body's edit history: [`Self::changes_since`] reads what
    /// was written or created after this call.
    pub fn journal_mark(&mut self) -> JournalMark {
        let epoch = self.journal.epoch + 1;
        self.journal.epoch = epoch;
        JournalMark {
            body: self.journal.body,
            epoch,
            faces: self.faces.keys().collect(),
            vertices: self.vertices.keys().collect(),
            edges: self.edges.keys().collect(),
            fins: self.half_edges.keys().collect(),
            shadow: super::edit_journal_shadow::Shadow::take(self),
        }
    }

    /// What changed since `mark` (see [`Changes`]). In builds with debug
    /// assertions, panics on a value changed without a stamp.
    pub fn changes_since(&self, mark: &JournalMark) -> Changes {
        let j = &self.journal;
        let after = |s: Option<&u64>| s.is_some_and(|&s| s > mark.epoch);
        let mut c = Changes::default();
        if mark.body != j.body {
            c.other_body = true;
            return c;
        }
        for v in self.vertices.keys() {
            if after(j.positions.get(v)) {
                c.moved_vertices.insert(v);
            }
            if !mark.vertices.contains(&v) && !after(j.carried_vertices.get(v)) {
                c.new_vertices.insert(v);
            }
        }
        for e in self.edges.keys() {
            if after(j.curves.get(e)) {
                c.curves.insert(e);
            }
            if !mark.edges.contains(&e) && !after(j.carried_edges.get(e)) {
                c.new_edges.insert(e);
            }
        }
        for f in self.faces.keys() {
            if after(j.surfaces.get(f)) {
                c.surfaces.insert(f);
            }
            if !mark.faces.contains(&f) && !after(j.carried_faces.get(f)) {
                c.new_faces.insert(f);
            }
        }
        for h in self.half_edges.keys() {
            if after(j.fins.get(h)) {
                c.fins.insert(h);
            }
            if !mark.fins.contains(&h) && !after(j.carried_fins.get(h)) {
                c.new_fins.insert(h);
            }
        }
        if let Some(shadow) = &mark.shadow {
            shadow.check(self, &c);
        }
        c
    }

    /// The edit journal (its stamps; read through marks).
    pub fn edit_journal(&self) -> &EditJournal {
        &self.journal
    }

    /// Set a fin's pcurve, stamped. A stale handle is ignored.
    pub fn set_fin_pcurve(&mut self, h: HalfEdgeHandle, pcurve: Option<Pcurve>) {
        if let Some(he) = self.half_edges.get_mut(h) {
            he.pcurve = pcurve;
            let s = self.journal.stamp();
            self.journal.fins.insert(h, s);
        }
    }

    /// Edit a fin's pcurve in place, stamped; `None` for a stale handle.
    pub fn edit_fin_pcurve<R>(
        &mut self,
        h: HalfEdgeHandle,
        f: impl FnOnce(&mut Option<Pcurve>) -> R,
    ) -> Option<R> {
        let he = self.half_edges.get_mut(h)?;
        let r = f(&mut he.pcurve);
        let s = self.journal.stamp();
        self.journal.fins.insert(h, s);
        Some(r)
    }

    /// Re-point a fin's origin, stamped (its edge's end moved).
    pub fn set_fin_origin(&mut self, h: HalfEdgeHandle, v: VertexHandle) {
        if let Some(he) = self.half_edges.get_mut(h) {
            he.origin = v;
            let s = self.journal.stamp();
            self.journal.fins.insert(h, s);
        }
    }

    /// Set an edge's curve, stamped. A stale handle is ignored.
    pub fn set_edge_curve(&mut self, e: EdgeHandle, curve: Option<CurveOnEdge>) {
        if let Some(edge) = self.edges.get_mut(e) {
            edge.curve = curve;
            let s = self.journal.stamp();
            self.journal.curves.insert(e, s);
        }
    }

    /// Edit an edge's curve in place, stamped; `None` for a stale handle.
    pub fn edit_edge_curve<R>(
        &mut self,
        e: EdgeHandle,
        f: impl FnOnce(&mut Option<CurveOnEdge>) -> R,
    ) -> Option<R> {
        let edge = self.edges.get_mut(e)?;
        let r = f(&mut edge.curve);
        let s = self.journal.stamp();
        self.journal.curves.insert(e, s);
        Some(r)
    }

    /// Set a vertex's position, stamped. A stale handle is ignored.
    pub fn set_vertex_position(&mut self, v: VertexHandle, p: Point3) {
        if let Some(vertex) = self.vertices.get_mut(v) {
            vertex.position = p;
            let s = self.journal.stamp();
            self.journal.positions.insert(v, s);
        }
    }

    /// A vertex for editing, its position stamped as written (an edit
    /// that only reads it over-reports, never under-reports).
    pub fn vertex_mut(&mut self, v: VertexHandle) -> Option<&mut crate::topology::Vertex> {
        let s = self.journal.stamp();
        let vertex = self.vertices.get_mut(v)?;
        self.journal.positions.insert(v, s);
        Some(vertex)
    }

    /// An edge for editing, its curve stamped as written.
    pub fn edge_mut(&mut self, e: EdgeHandle) -> Option<&mut crate::topology::Edge> {
        let s = self.journal.stamp();
        let edge = self.edges.get_mut(e)?;
        self.journal.curves.insert(e, s);
        Some(edge)
    }

    /// A fin for editing, its pcurve and origin stamped as written.
    pub fn fin_mut(&mut self, h: HalfEdgeHandle) -> Option<&mut crate::topology::HalfEdge> {
        let s = self.journal.stamp();
        let he = self.half_edges.get_mut(h)?;
        self.journal.fins.insert(h, s);
        Some(he)
    }

    /// Set a face's surface, stamped. A stale handle is ignored.
    pub fn set_face_surface(&mut self, f: FaceHandle, surface: Option<SurfaceOnFace>) {
        if let Some(face) = self.faces.get_mut(f) {
            let replaced = lies_elsewhere(face.surface.as_ref(), surface.as_ref());
            face.surface = surface;
            let s = self.journal.stamp();
            self.journal.surfaces.insert(f, s);
            if replaced {
                self.faces.set_origin(f, Origin::Unstated);
            }
        }
    }

    /// Edit a face's surface in place, stamped; `None` for a stale handle.
    pub fn edit_face_surface<R>(
        &mut self,
        f: FaceHandle,
        edit: impl FnOnce(&mut Option<SurfaceOnFace>) -> R,
    ) -> Option<R> {
        let face = self.faces.get_mut(f)?;
        let r = edit(&mut face.surface);
        let s = self.journal.stamp();
        self.journal.surfaces.insert(f, s);
        Some(r)
    }

    /// A face for editing, its surface stamped as written.
    pub fn face_mut(&mut self, f: FaceHandle) -> Option<&mut crate::topology::Face> {
        let s = self.journal.stamp();
        let face = self.faces.get_mut(f)?;
        self.journal.surfaces.insert(f, s);
        Some(face)
    }

    /// Move every vertex by `f`, each stamped (a whole-body transform).
    pub fn map_vertex_positions(&mut self, f: impl Fn(Point3) -> Point3) {
        let s = self.journal.stamp();
        for (v, vertex) in self.vertices.iter_mut() {
            vertex.position = f(vertex.position);
            self.journal.positions.insert(v, s);
        }
    }

    /// Edit every edge's curve, each stamped (a whole-body transform).
    pub fn edit_all_edge_curves(&mut self, f: impl Fn(&mut Option<CurveOnEdge>)) {
        let s = self.journal.stamp();
        for (e, edge) in self.edges.iter_mut() {
            f(&mut edge.curve);
            self.journal.curves.insert(e, s);
        }
    }

    /// Edit every face's surface, each stamped (a whole-body transform).
    pub fn edit_all_face_surfaces(&mut self, f: impl Fn(&mut Option<SurfaceOnFace>)) {
        let s = self.journal.stamp();
        for (h, face) in self.faces.iter_mut() {
            f(&mut face.surface);
            self.journal.surfaces.insert(h, s);
        }
    }

    /// Stamp a fin as changed without a write through this module (a
    /// face-use pcurve of it stored or removed).
    pub fn journal_touch_fin(&mut self, h: HalfEdgeHandle) {
        if self.half_edges.contains_key(h) {
            let s = self.journal.stamp();
            self.journal.fins.insert(h, s);
        }
    }

    /// Record an edge, its fins and its end vertices as carried in
    /// unchanged from elsewhere (an operand's edge copied into a result):
    /// created after a mark, they are not new. A later write still stamps
    /// them.
    pub fn journal_carry_edge(&mut self, e: EdgeHandle) {
        if !self.edges.contains_key(e) {
            return;
        }
        let s = self.journal.stamp();
        let fins: Vec<_> = self
            .edge_fins(e)
            .into_iter()
            .filter_map(|h| Some((h, self.half_edges.get(h)?.origin)))
            .collect();
        self.journal.carried_edges.insert(e, s);
        for (h, v) in fins {
            self.journal.carried_fins.insert(h, s);
            self.journal.carried_vertices.insert(v, s);
        }
    }

    /// Record a face as carried in with its surface unchanged (a kept
    /// fragment of an operand face): created after a mark, it is not new.
    pub fn journal_carry_face(&mut self, f: FaceHandle) {
        if self.faces.contains_key(f) {
            let s = self.journal.stamp();
            self.journal.carried_faces.insert(f, s);
        }
    }

    /// Record a vertex as carried in unchanged (see
    /// [`Self::journal_carry_edge`]).
    pub fn journal_carry_vertex(&mut self, v: VertexHandle) {
        if self.vertices.contains_key(v) {
            let s = self.journal.stamp();
            self.journal.carried_vertices.insert(v, s);
        }
    }
}

#[cfg(test)]
#[path = "edit_journal_tests.rs"]
mod tests;
