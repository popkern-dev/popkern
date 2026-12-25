//! Which way a component of face meshes faces: whether it bounds a
//! cavity, whether it is closed, and what its faces' flags say.

use popkern_core::topology::BRep;

/// Whether a component is the skin round a cavity: the void its faces
/// front is a bounded one, and they are what bounds it (a solid standing
/// free in that void fronts it too, from within).
///
/// The body says so itself. Casting a ray at the other components' facets
/// did not: a cavity 2e-8 m from the wall has facets that stand through
/// the wall's, and read as outside it at one chord height and inside at
/// the next, its volume added to the solid's instead of taken away
/// (generated corpus FG-I 3027).
pub(super) fn is_cavity_skin(
    brep: &BRep,
    component: &[usize],
    face_meshes: &[crate::mesh::FaceMesh],
) -> bool {
    let Some(shell) = component
        .iter()
        .find_map(|&f| brep.face_front_shell(face_meshes[f].face))
    else {
        return false;
    };
    brep.cavity_regions()
        .into_iter()
        .any(|void| brep.region_outer_shell(void) == Some(shell))
}

/// The area of a component's facets facing out by their faces' flags less
/// that facing in, as `flip` turns them. A mesher winds a face by its ring,
/// and a cone's face cut off from its neighbours kept a winding its flag
/// denied: the body's volume read 1.277 for 1.134 (generated corpus CQ-X
/// 8041, PK-1397).
pub(super) fn flag_agreement(
    brep: &BRep,
    component: &[usize],
    flip: &[Option<bool>],
    face_meshes: &[crate::mesh::FaceMesh],
) -> f64 {
    let mut agreement = 0.0;
    for &f in component {
        let fm = &face_meshes[f];
        let Some(sof) = brep.faces.get(fm.face).and_then(|x| x.surface.as_ref()) else {
            continue;
        };
        let turned = if flip[f] == Some(true) { -1.0 } else { 1.0 };
        for t in &fm.triangles {
            let [a, b, c] = t.map(|i| &fm.vertices[i]);
            let twice = (b.position - a.position).cross(&(c.position - a.position));
            if let Some(out) = sof.folded_normal(a.uv.0, a.uv.1) {
                agreement += turned * twice.length() * out.dot(&twice).signum();
            }
        }
    }
    agreement
}

/// Whether a component is topologically closed: every edge of every
/// member face has its other face in the component too. (Balancing
/// the meshes' boundary segments read closed bodies as open — face
/// meshes still carry T-junctions here, before the crack zipper — and
/// left them inside-out: jack_in_the_box's 3-face bodies and io1-tc
/// meshed at negative volume, caught by the corpus OCC volume gate.)
pub(super) fn component_is_closed(
    brep: &BRep,
    component: &[usize],
    face_meshes: &[crate::mesh::FaceMesh],
) -> bool {
    let faces: popkern_math::hash::FastHashSet<_> =
        component.iter().map(|&f| face_meshes[f].face).collect();
    faces.iter().all(|&face| {
        let Some(data) = brep.faces.get(face) else {
            return false;
        };
        std::iter::once(data.outer_loop)
            .chain(data.inner_loops.iter().copied())
            .all(|lh| {
                let Some(start) = brep.loops.get(lh).map(|l| l.half_edge) else {
                    return false;
                };
                let mut he = start;
                for _ in 0..=brep.half_edges.len() {
                    let Some(h) = brep.half_edges.get(he) else {
                        return false;
                    };
                    let other = h
                        .mate()
                        .and_then(|m| brep.half_edges.get(m))
                        .and_then(|t| brep.loops.get(t.loop_))
                        .map(|l| l.face);
                    if !other.is_some_and(|o| faces.contains(&o)) {
                        return false;
                    }
                    he = h.next;
                    if he == start {
                        break;
                    }
                }
                true
            })
    })
}
