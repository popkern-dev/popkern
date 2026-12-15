//! Which faces of a self-intersection scan share an edge (PK-1405 split
//! from `self_intersection_pair_scan.rs` for the 500-line cap): such
//! pairs meet along their shared weld by construction and are never
//! tested.

use popkern_math::hash::FastHashSet as HashSet;

use crate::topology::{BRep, FaceHandle};

impl BRep {
    /// Index pairs `(i, j)`, `i < j`, of `face_keys` whose faces share an
    /// edge of any loop (a mate's face, or a general body's ring).
    pub(super) fn adjacent_face_pairs(&self, face_keys: &[FaceHandle]) -> HashSet<(usize, usize)> {
        let mut adjacent: HashSet<(usize, usize)> = HashSet::default();
        for (i, &fk) in face_keys.iter().enumerate() {
            let face = &self.faces[fk];
            // ALL loops: faces welded along an INNER rim are
            // adjacent exactly like outer-loop neighbours; the
            // outer-only walk missed them and ran the SI probe
            // against the pair's own shared weld.
            let loop_handles: Vec<crate::topology::LoopHandle> = std::iter::once(face.outer_loop)
                .chain(face.inner_loops.iter().copied())
                .collect();
            for lh in loop_handles {
                let Some(loop_data) = self.loops.get(lh) else {
                    continue;
                };
                let start_he_handle = loop_data.half_edge;
                // Empty loop — skip
                if !self.half_edges.contains_key(start_he_handle) {
                    continue;
                }
                let mut he_handle = start_he_handle;
                // Walk the outer loop; guard against cycles larger than the mesh.
                let bound = self.half_edges.len().max(1);
                for _ in 0..=bound {
                    let he = match self.half_edges.get(he_handle) {
                        Some(h) => h,
                        None => break,
                    };
                    // A mate's face directly; a longer ring's (a general
                    // body's) collected.
                    let mate_face = he
                        .mate()
                        .and_then(|m| self.half_edges.get(m))
                        .and_then(|t| self.loops.get(t.loop_))
                        .map(|l| l.face);
                    let ring_faces = match mate_face {
                        Some(_) => Vec::new(),
                        None => self.ring_neighbour_faces(he_handle),
                    };
                    for twin_face in mate_face.into_iter().chain(ring_faces) {
                        if let Some(j) = face_keys.iter().position(|&k| k == twin_face)
                            && i != j
                        {
                            let pair = if i < j { (i, j) } else { (j, i) };
                            adjacent.insert(pair);
                        }
                    }
                    he_handle = he.next;
                    if he_handle == start_he_handle {
                        break;
                    }
                }
            }
        }
        adjacent
    }
}
