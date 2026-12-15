//! The faces a blend did not author (PK-1415). The post-blend repairs
//! that read the whole body (`surface_fix::correct_face_surfaces`,
//! `sliver_absorb`) take only faces the operation created or changed:
//! the rest are the input's and none of theirs to repair.
//!
//! Without the scope, a fillet on a block's top edge rewrote a tapped
//! hole's thread runout faces at the bottom: their loop vertices all lie
//! at the bore radius, so the bore cylinder fitted them, while their
//! own coiled NURBS surface read 0.69 off them (a projection landing a
//! pitch away, on the next turn); surface repair gave them the cylinder,
//! and sliver absorption then
//! merged them into the bore as faces on one surface. Their fins lay
//! 0.379 off the cylinder and the territory gate declined the fillet:
//! every fillet after a tapped hole failed so.

use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::topology::{BRep, FaceHandle, HalfEdgeHandle};

/// The fins of `face`'s loops, outer and inner, sorted.
fn face_fins(brep: &BRep, face: FaceHandle) -> Option<Vec<HalfEdgeHandle>> {
    let f = brep.faces.get(face)?;
    let mut fins = Vec::new();
    for l in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
        let start = brep.loops.get(l)?.half_edge;
        let mut he = start;
        loop {
            fins.push(he);
            he = brep.half_edges.get(he)?.next;
            if he == start || fins.len() > brep.half_edges.len() {
                break;
            }
        }
    }
    fins.sort();
    Some(fins)
}

/// The faces of `served` the operation left as they were in `source`:
/// the same handle, the same surface and the same fins.
pub(crate) fn untouched_faces(source: &BRep, served: &BRep) -> HashSet<FaceHandle> {
    served
        .faces
        .iter()
        .filter(|(h, f)| {
            source.faces.get(*h).is_some_and(|g| {
                g.surface == f.surface
                    && face_fins(source, *h).is_some_and(|a| face_fins(served, *h) == Some(a))
            })
        })
        .map(|(h, _)| h)
        .collect()
}
