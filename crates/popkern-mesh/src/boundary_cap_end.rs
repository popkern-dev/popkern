//! A leaning boundary cap whose apex sits beside one end of its chord:
//! the apex is collapsed onto that end (see the parent module).
//!
//! A chord split puts its new vertex in the chord's middle, and where the
//! edge's curve bows past the apex both halves lean the more for it (a
//! coil's ground rim, the apex a twenty-fifth of the chord from its end:
//! 12.6° became 72°). The end is a vertex of the mesh already, so merging
//! the apex into it changes one face's mesh and no shared sample.

use super::repair::{MeshTopology, NEW, plan_apex_collapse};
use super::{STEP_SLACK, cap_surface, triangle_tilt};
use crate::mesh::FaceMesh;
use popkern_core::topology::BRep;

/// Collapse the apexes of `leaning`'s caps tilting past `bound` onto the
/// nearer end of their chord, where every facet round the apex then lies
/// within `bound` and a split's slack: the chord's next apex stands
/// farther off, and the next round splits the chord under it. Returns the
/// meshes changed.
pub(super) fn collapse_leaning_apexes(
    brep: &BRep,
    meshes: &mut [FaceMesh],
    leaning: &[usize],
    bound: f64,
) -> Vec<usize> {
    let mut changed = Vec::new();
    for &mi in leaning {
        let fm = &mut meshes[mi];
        let Some(surface) = cap_surface(brep, fm.face) else {
            continue;
        };
        // One collapse at a time: the next reads the mesh it left.
        while let Some((end, apex, star)) = super::boundary_edges(fm)
            .into_iter()
            .filter(|&(_, _, ti)| {
                triangle_tilt(fm, &surface, fm.triangles[ti]).is_some_and(|t| t > bound)
            })
            .find_map(|(a, b, cap)| plan(fm, &surface, (a, b, cap), bound))
        {
            for t in &mut fm.triangles {
                if t.contains(&apex) && t.contains(&end) {
                    *t = [end; 3];
                }
            }
            for (ti, t) in star {
                fm.triangles[ti] = t.map(|i| if i == NEW { end } else { i });
            }
            fm.triangles
                .retain(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]);
            changed.push(mi);
        }
    }
    changed
}

/// A planned collapse: the end, the apex and the triangles round the apex
/// rewritten, `NEW` standing for the end.
type Collapse = (usize, usize, Vec<(usize, [usize; 3])>);

/// The collapse of cap `cap`'s apex onto the nearer end of its chord
/// `(a, b)`: the end, the apex and the rewritten triangles round it.
fn plan(
    fm: &FaceMesh,
    surface: &super::CapSurface<'_>,
    (a, b, cap): (usize, usize, usize),
    bound: f64,
) -> Option<Collapse> {
    let at = |i: usize| fm.vertices[i].position;
    let apex = fm.triangles[cap].into_iter().find(|&v| v != a && v != b)?;
    let end = if at(apex).distance_to(&at(a)) <= at(apex).distance_to(&at(b)) {
        a
    } else {
        b
    };
    let mut topo = MeshTopology::of(fm);
    let around = |topo: &MeshTopology, v: usize| -> popkern_math::hash::FastHashSet<usize> {
        let near = topo.incident.get(&v).into_iter().flatten();
        near.flat_map(|&t| fm.triangles[t]).collect()
    };
    // The two triangles on the collapsed edge vanish; their third corners
    // are all the neighbours its ends may share, or the mesh pinches.
    let shared = around(&topo, apex)
        .intersection(&around(&topo, end))
        .filter(|&&v| v != apex && v != end)
        .count();
    if shared != 2 {
        return None;
    }
    if let Some(list) = topo.incident.get_mut(&apex) {
        list.retain(|&t| !fm.triangles[t].contains(&end));
    }
    let star = plan_apex_collapse(
        fm,
        surface,
        cap,
        apex,
        &fm.vertices[end],
        &topo,
        (bound, STEP_SLACK),
    )?;
    let corner = |i: usize| &fm.vertices[if i == NEW { end } else { i }];
    star.iter()
        .all(|&(_, t)| {
            super::tilt_of(t.map(|i| corner(i).position), t.map(|i| corner(i).normal))
                .is_some_and(|x| x <= bound + STEP_SLACK)
        })
        .then_some((end, apex, star))
}

#[cfg(test)]
#[path = "boundary_cap_end_tests.rs"]
mod tests;
