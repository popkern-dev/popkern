//! Appending one body to another (PK-1102): every entity of the
//! appended body copied into fresh handles, its links remapped, no
//! welding. The two bodies' regions stay apart and share nothing but
//! the outside, which is one region.

use crate::topology::entity_table::{EntityKey, EntityTable};
use popkern_math::hash::FastHashMap as HashMap;

use slotmap::{Key, SlotMap};

use super::{
    BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, RegionHandle, ShellHandle,
    VertexHandle,
};

/// Where each entity of an appended body went ([`BRep::append_body`]).
#[derive(Debug, Clone, Default)]
pub struct AppendMap {
    /// Vertices.
    pub vertices: HashMap<VertexHandle, VertexHandle>,
    /// Edges.
    pub edges: HashMap<EdgeHandle, EdgeHandle>,
    /// Fins.
    pub half_edges: HashMap<HalfEdgeHandle, HalfEdgeHandle>,
    /// Loops.
    pub loops: HashMap<LoopHandle, LoopHandle>,
    /// Faces.
    pub faces: HashMap<FaceHandle, FaceHandle>,
    /// Shells.
    pub shells: HashMap<ShellHandle, ShellHandle>,
    /// Regions; the appended body's outside maps to this body's.
    pub regions: HashMap<RegionHandle, RegionHandle>,
}

/// `h` through `map`; a handle the appended body did not hold (a null
/// or dangling link of a body under construction) stays null, so a
/// broken input is carried as broken rather than pointing into `self`.
fn remap<K: Key>(map: &HashMap<K, K>, h: K) -> K {
    map.get(&h).copied().unwrap_or_default()
}

/// Insert a clone of every value of `from` into `into`, recording
/// where each went.
fn copy_arena<K: EntityKey, V: Clone>(
    from: &SlotMap<K, V>,
    into: &mut EntityTable<K, V>,
    map: &mut HashMap<K, K>,
) {
    for (h, value) in from {
        map.insert(h, into.insert(value.clone()));
    }
}

impl BRep {
    /// Append `other` to this body: every vertex, edge, fin, loop,
    /// face, shell and region of `other` is copied into fresh handles
    /// with its geometry, names, tolerances and roles, every link
    /// (loop cycles, edge rings, face sides, anchors, ownership)
    /// remapped. Its outside is this
    /// body's outside: the shells it held move there. Nothing is welded: the result holds
    /// both bodies side by side. Returns where each entity went.
    pub fn append_body(&mut self, other: &BRep) -> AppendMap {
        let mut m = AppendMap::default();
        copy_arena(&other.vertices, &mut self.vertices, &mut m.vertices);
        for (h, edge) in &other.edges {
            let new = self.insert_edge_tracked(edge.clone());
            m.edges.insert(h, new);
        }
        for (&old, &new) in &m.vertices {
            self.taken_from(new, other, old);
        }
        for (&old, &new) in &m.edges {
            self.taken_from(new, other, old);
        }
        copy_arena(&other.half_edges, &mut self.half_edges, &mut m.half_edges);
        copy_arena(&other.loops, &mut self.loops, &mut m.loops);
        copy_arena(&other.faces, &mut self.faces, &mut m.faces);
        for (&old, &new) in &m.faces {
            self.taken_from(new, other, old);
        }
        copy_arena(&other.shells, &mut self.shells, &mut m.shells);
        m.regions.insert(other.outside, self.outside);
        for (h, region) in &other.regions {
            if h != other.outside {
                m.regions.insert(h, self.regions.insert(region.clone()));
            }
        }

        for &new in m.vertices.values() {
            let v = &mut self.vertices.at(new);
            v.outgoing = remap(&m.half_edges, v.outgoing);
        }
        for &new in m.edges.values() {
            let e = &mut self.edges.at(new);
            e.half_edge = remap(&m.half_edges, e.half_edge);
        }
        for &new in m.half_edges.values() {
            let Some(f) = self.fin_mut(new) else {
                continue;
            };
            f.origin = remap(&m.vertices, f.origin);
            f.ring.next = remap(&m.half_edges, f.ring.next);
            f.ring.prev = remap(&m.half_edges, f.ring.prev);
            f.next = remap(&m.half_edges, f.next);
            f.prev = remap(&m.half_edges, f.prev);
            f.edge = remap(&m.edges, f.edge);
            f.loop_ = remap(&m.loops, f.loop_);
        }
        for &new in m.loops.values() {
            let l = &mut self.loops.at(new);
            l.half_edge = remap(&m.half_edges, l.half_edge);
            l.face = remap(&m.faces, l.face);
            l.vertex = l.vertex.map(|v| remap(&m.vertices, v));
        }
        for &new in m.faces.values() {
            let f = &mut self.faces.at(new);
            f.outer_loop = remap(&m.loops, f.outer_loop);
            for l in &mut f.inner_loops {
                *l = remap(&m.loops, *l);
            }
            f.back = remap(&m.shells, f.back);
            f.front = remap(&m.shells, f.front);
        }
        for &new in m.shells.values() {
            let s = &mut self.shells.at(new);
            s.face = remap(&m.faces, s.face);
            s.region = remap(&m.regions, s.region);
            for e in &mut s.wire_edges {
                *e = remap(&m.edges, *e);
            }
            s.acorn = s.acorn.map(|v| remap(&m.vertices, v));
        }
        for (&old, &new) in &m.regions {
            if old != other.outside {
                let r = &mut self.regions.at(new);
                r.shell = remap(&m.shells, r.shell);
            }
        }
        m
    }
}

#[cfg(test)]
#[path = "brep_append_tests.rs"]
mod tests;
