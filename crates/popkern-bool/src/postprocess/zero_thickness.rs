//! Zero-thickness self-contact in a served boolean result (PK-964).
//!
//! A manifold B-rep never puts two of its vertices, or two of its
//! edges, in the same place. When a boolean's operands touch along an
//! edge or at a point, every route that can serve the result has had to
//! split the contact into coincident copies to keep the half-edge
//! structure two-manifold: two bodies sharing one point position, two
//! edges sharing one curve. That body is non-manifold in fact — it
//! fails `validate_all`, a slicer opens it — and under decision D1 the
//! boolean declines with the contacts instead of serving it.
//!
//! Detection is route-independent and read off the neighbourhoods:
//! where the body holds coincident copies (distinct vertices within the
//! linear tolerance that no edge joins, distinct edges whose end points
//! and midpoints coincide) they are glued on a clone, and the contacts
//! are where the glued body touches itself (`BRep::contacts`); a body
//! without copies has its pinch uses (`pinched_vertex`), one vertex
//! shared by separate fans.
//!
//! Contacts that share no topology at all leave the result as separate
//! shells that merely touch, which neither test sees: those are
//! `shell_contact`'s.

use popkern_math::hash::FastHashMap as HashMap;
use std::collections::{BTreeMap, BTreeSet};

use popkern_core::euler::EulerError;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

use popkern_core::topology::ContactEntity;

use crate::error::{ContactKind, NonManifoldContact};

fn edge_ends(brep: &BRep, e: EdgeHandle) -> Option<(VertexHandle, VertexHandle)> {
    let edge = brep.edges.get(e)?;
    let he = brep.half_edges.get(edge.half_edge)?;
    let tw = he.mate().and_then(|m| brep.half_edges.get(m))?;
    Some((he.origin, tw.origin))
}

fn edge_mid(brep: &BRep, e: EdgeHandle) -> Option<Point3> {
    let edge = brep.edges.get(e)?;
    if let Some(c) = &edge.curve {
        return Some(c.geometry.point_at(0.5 * (c.t_start + c.t_end)));
    }
    let (a, b) = edge_ends(brep, e)?;
    let (pa, pb) = (
        brep.vertices.get(a)?.position,
        brep.vertices.get(b)?.position,
    );
    Some(pa + (pb - pa) * 0.5)
}

/// Every zero-thickness self-contact of `brep`, in handle order, or
/// `BoolError::VertexIdentityDefect` where coincident copies cannot be
/// glued (tangency design §6.1, R4.2; audit G2): whether such copies are
/// one point the construction failed to identify or a real contact is
/// undecided, so they are not reported as the result's contacts. A glue
/// that declines where the body holds no coincident copies (it declined
/// on an entity no copy test sees, such as a ring's wedge between
/// regions) has no identity to decide: the body's contacts are its
/// pinch uses, as read before the glue (the found tier scene in
/// `boundary_junctions.rs`, a record grazing a face edge, failed when
/// that glue's decline was read as a defect with no copies). A glue
/// that declines only on its ring's radial order has decided the copies
/// are one place and left their ring unordered (its own registered
/// `Undecided RadialOrderDecline` line): the copies are where the body
/// touches itself, its contacts (tier scene 13755, a ball inside a box
/// touching its face, whose A - B read the defect).
pub(crate) fn zero_thickness_contacts(
    brep: &BRep,
    tolerance: &Tolerance,
) -> Result<Vec<NonManifoldContact>, crate::error::BoolError> {
    match glued_reading(brep) {
        Ok(found) => Ok(found.into_iter().map(|(c, _)| c).collect()),
        Err(glue) => {
            let copies = copy_findings(brep, tolerance);
            if copies.is_empty() {
                return Ok(super::pinched_vertex::pinched_vertices(brep)
                    .into_iter()
                    .map(|(c, _)| c)
                    .collect());
            }
            if matches!(glue, EulerError::RadialOrder(_)) {
                return Ok(copies.into_iter().map(|(c, _)| c).collect());
            }
            let locations = copies.into_iter().map(|(c, _)| c.location).collect();
            Err(crate::error::BoolError::VertexIdentityDefect {
                locations,
                reason: glue.to_string(),
            })
        }
    }
}

/// [`zero_thickness_contacts`] with the entities that meet at each; where
/// the glue declines, the coincident copies and pinch uses as found (the
/// tests' reading).
///
/// Decided on the neighbourhoods alone (PK-1130, tangency design §6.1,
/// W5): the body is glued where anything coincides (a touch construction
/// marked is two vertices or two edges in one place, `marked_with`) and
/// its contacts are where the glued body touches itself
/// (`BRep::contacts`: rings of more than two face uses, vertices of more
/// than one use, a contact edge's ends), its entities the glued body's.
/// No geometric test decides whether to look: the coincident-copy
/// trigger that did was deleted after a full-tier shadow (24286
/// scenes, one differing: a ring of four fins with no copies, which the
/// trigger could not see).
#[cfg(test)]
pub(crate) fn zero_thickness_findings(
    brep: &BRep,
    tolerance: &Tolerance,
) -> Vec<(NonManifoldContact, Vec<ContactEntity>)> {
    glued_reading(brep).unwrap_or_else(|_| {
        let mut out = copy_findings(brep, tolerance);
        out.extend(super::pinched_vertex::pinched_vertices(brep));
        out
    })
}

/// The contacts of `brep` glued where anything coincides, or the glue's
/// reason for declining (a `CoincidentGlueDeclined` line).
fn glued_reading(brep: &BRep) -> Result<Vec<(NonManifoldContact, Vec<ContactEntity>)>, EulerError> {
    use popkern_core::mechanism::{Mechanism, enabled};
    if !enabled(Mechanism::CoincidentGlueBeforeContacts) {
        return Ok(topology_contacts(brep));
    }
    if !brep.may_glue_coincident() {
        // Nothing coincident: the body is its own glued reading.
        return Ok(topology_contacts(brep));
    }
    let mut glued = brep.clone();
    match glued.glue_coincident() {
        Ok(_) => Ok(topology_contacts(&glued)),
        Err(e) => {
            popkern_core::decision::emit(crate::decision::BoolDecision::CoincidentGlueDeclined {
                error: e.clone(),
            });
            Err(e)
        }
    }
}

/// The contacts `brep`'s topology holds.
fn topology_contacts(brep: &BRep) -> Vec<(NonManifoldContact, Vec<ContactEntity>)> {
    brep.contacts()
        .into_iter()
        .map(|c| {
            let kind = match c.kind {
                popkern_core::topology::TopologyContactKind::Edge => ContactKind::Edge,
                popkern_core::topology::TopologyContactKind::Vertex => ContactKind::Vertex,
            };
            (
                NonManifoldContact {
                    kind,
                    location: c.location,
                },
                c.entities,
            )
        })
        .collect()
}

/// The coincident copies in `brep`: clusters of vertices within the
/// linear tolerance that no edge joins, and edges whose end points and
/// midpoints coincide, each with the copies that meet there: the
/// contacts reported where the glue declines, and the `contacts` trace.
fn copy_findings(
    brep: &BRep,
    tolerance: &Tolerance,
) -> Vec<(NonManifoldContact, Vec<ContactEntity>)> {
    let mut out = Vec::new();

    // Vertices joined by an edge are allowed to be close (a short edge
    // is a feature, not a contact); the set is built at the first close
    // pair, which most results never have.
    let mut joined: Option<BTreeSet<(VertexHandle, VertexHandle)>> = None;
    let joined_pair = |joined: &mut Option<BTreeSet<_>>, pair| {
        joined
            .get_or_insert_with(|| {
                brep.edges
                    .keys()
                    .filter_map(|e| edge_ends(brep, e))
                    .map(|(a, b)| (a.min(b), a.max(b)))
                    .collect()
            })
            .contains(&pair)
    };
    // Close pairs by a sweep over x (each vertex against the later ones
    // within the tolerance in x), then in handle order: the later
    // vertex of each pair names it, as it meets the earlier ones.
    let mut by_x: Vec<(f64, VertexHandle, Point3)> = brep
        .vertices
        .iter()
        .map(|(v, vx)| (vx.position.x, v, vx.position))
        .collect();
    by_x.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut close: Vec<(VertexHandle, VertexHandle)> = Vec::new();
    for (k, &(x, v, p)) in by_x.iter().enumerate() {
        for &(xw, w, q) in &by_x[k + 1..] {
            if xw - x > tolerance.linear_reach() {
                break;
            }
            if tolerance.within_linear(q.distance_to(&p)) {
                close.push((v.max(w), v.min(w)));
            }
        }
    }
    close.sort();
    // One contact per cluster of close vertices (not joined by an
    // edge), naming every copy: a contact excuses the faces at its
    // entities pairwise, so three copies recorded as two chained pairs
    // left the outer two faces' touch unexcused (measured: a split
    // three-rod exactly-one declined on faces meeting at a vertex
    // split three ways).
    let mut cluster: BTreeMap<VertexHandle, VertexHandle> = BTreeMap::new();
    fn root(cluster: &BTreeMap<VertexHandle, VertexHandle>, mut v: VertexHandle) -> VertexHandle {
        while let Some(&up) = cluster.get(&v).filter(|&&up| up != v) {
            v = up;
        }
        v
    }
    for (v, w) in close {
        if joined_pair(&mut joined, (w, v)) {
            continue;
        }
        let (rv, rw) = (root(&cluster, v), root(&cluster, w));
        cluster.entry(rv).or_insert(rv);
        cluster.entry(rw).or_insert(rw);
        if rv != rw {
            // The smallest handle roots its cluster.
            cluster.insert(rv.max(rw), rv.min(rw));
        }
    }
    let mut members: BTreeMap<VertexHandle, Vec<VertexHandle>> = BTreeMap::new();
    for &v in cluster.keys() {
        members.entry(root(&cluster, v)).or_default().push(v);
    }
    for (first, copies) in members {
        out.push((
            NonManifoldContact {
                kind: ContactKind::Vertex,
                location: brep.vertices[first].position,
            },
            copies.into_iter().map(ContactEntity::Vertex).collect(),
        ));
    }

    // Coincident edges: same end vertices (or coincident ones), same
    // midpoint.
    let mut by_ends: HashMap<(VertexHandle, VertexHandle), Vec<EdgeHandle>> = HashMap::default();
    let mut edges: Vec<EdgeHandle> = brep.edges.keys().collect();
    edges.sort();
    for &e in &edges {
        if let Some((a, b)) = edge_ends(brep, e) {
            by_ends.entry((a.min(b), a.max(b))).or_default().push(e);
        }
    }
    let mut groups: Vec<&Vec<EdgeHandle>> = by_ends.values().filter(|g| g.len() > 1).collect();
    groups.sort();
    for group in groups {
        let mids: Vec<Option<Point3>> = group.iter().map(|&e| edge_mid(brep, e)).collect();
        for i in 0..group.len() {
            for j in (i + 1)..group.len() {
                if let (Some(a), Some(b)) = (mids[i], mids[j])
                    && tolerance.within_linear(a.distance_to(&b))
                {
                    out.push((
                        NonManifoldContact {
                            kind: ContactKind::Edge,
                            location: a,
                        },
                        vec![ContactEntity::Edge(group[i]), ContactEntity::Edge(group[j])],
                    ));
                }
            }
        }
    }
    out
}

/// An identity defect repaired (PK-1130, tangency design §6.1): a body
/// that holds coincident entities and is a manifold once they are glued
/// had one point the construction failed to identify, and is served
/// glued (an `IdentityRepair` shadow line); one still non-manifold
/// keeps its contacts. Whether anything coincides is the glue's own
/// count, not a geometric copy test (W5). Measured over the whole
/// kernel suite before the switch: 299 firings, 298 real contacts, 1
/// glue declined, no identity defect. Returns whether it repaired.
pub(crate) fn repair_identity_copies(brep: &mut BRep, _tolerance: &Tolerance) -> bool {
    if !brep.may_glue_coincident() {
        return false;
    }
    let mut glued = brep.clone();
    let Ok(count) = glued.glue_coincident() else {
        return false;
    };
    if count == popkern_core::euler::CoincidentGlue::default() {
        return false;
    }
    let manifold = glued
        .vertex_neighbourhoods()
        .iter()
        .all(|(_, n)| n.is_manifold())
        && glued.edges.keys().all(|e| {
            !matches!(
                glued.edge_neighbourhood(e),
                popkern_core::topology::EdgeNeighbourhood::Ring { .. }
            )
        });
    if !manifold || !glued.validate_all().is_empty() {
        return false;
    }
    *brep = glued;
    popkern_core::decision::emit(crate::decision::BoolDecision::IdentityRepair {
        repaired: count.vertices + count.edges,
    });
    true
}

/// Each zero-thickness finding of `brep` with, for every vertex in it,
/// its incident edges and where they lead (the `contacts` trace topic):
/// what to read when a result declines on a contact it should not have.
pub(crate) fn trace_findings(brep: &BRep, tolerance: &Tolerance) {
    for (contact, entities) in copy_findings(brep, tolerance)
        .into_iter()
        .chain(super::pinched_vertex::pinched_vertices(brep))
    {
        eprintln!("  [contacts] {:?} at {:?}", contact.kind, contact.location);
        for e in entities {
            let ContactEntity::Vertex(v) = e else {
                eprintln!("    {e:?}");
                continue;
            };
            eprintln!("    vertex {v:?}:");
            for (eh, _) in brep.edges.iter() {
                let Some((a, b)) = edge_ends(brep, eh) else {
                    continue;
                };
                if a != v && b != v {
                    continue;
                }
                let other = if a == v { b } else { a };
                let faces: Vec<_> = brep
                    .half_edges
                    .values()
                    .filter(|h| h.edge == eh)
                    .filter_map(|h| brep.loops.get(h.loop_).map(|l| l.face))
                    .collect();
                eprintln!(
                    "      edge {eh:?} to {:?} on faces {faces:?}",
                    brep.vertices.get(other).map(|x| x.position)
                );
            }
        }
    }
}

/// Whether `point` lies on a face of `body` among `aabbs`: within the
/// linear tolerance of the face's surface, inside or on its trim. The
/// ray vote of point classification has no on-boundary verdict of its
/// own (a point on a contact line votes either way), so contact points
/// are recognised geometrically.
pub(crate) fn on_body_boundary(
    point: &Point3,
    body: &BRep,
    aabbs: &[(FaceHandle, Aabb)],
    tolerance: &Tolerance,
) -> bool {
    aabbs
        .iter()
        .any(|(face, aabb)| on_face(point, body, *face, aabb, tolerance))
}

pub(crate) fn on_face(
    point: &Point3,
    body: &BRep,
    face: FaceHandle,
    aabb: &Aabb,
    tolerance: &Tolerance,
) -> bool {
    use popkern_core::geometry::surface::SurfaceEval;
    use popkern_core::validation::FaceUvContainment;
    let linear = tolerance.linear();
    let probe = Aabb {
        min: *point,
        max: *point,
    };
    if !aabb.overlaps(&probe, linear) {
        return false;
    }
    let Some(surface) = body.faces.get(face).and_then(|f| f.surface.as_ref()) else {
        return false;
    };
    let Some((u, v)) =
        popkern_core::geometry::uv_projection::project_point_to_uv(&surface.geometry, point)
    else {
        return false;
    };
    surface.geometry.point_at(u, v).distance_to(point) <= linear
        && body
            .face_uv_trim_containment(face, &surface.geometry, u, v)
            .is_some_and(|c| c != FaceUvContainment::Outside)
}

#[cfg(test)]
mod identity_tests {
    use super::*;
    use popkern_core::geometry::Transform3;

    /// Two cubes touching along an edge, put side by side in one body:
    /// their coincident copies are a real contact (a ring of four fins
    /// once glued), so nothing is repaired and the contacts stay; a lone
    /// cube has no copies at all.
    #[test]
    fn a_real_contact_is_not_repaired() {
        let tol = Tolerance::default();
        let mut body = BRep::unit_cube(tol).expect("cube");
        body.append_body(
            &BRep::unit_cube(tol)
                .expect("cube")
                .transform(&Transform3::translation(1.0, 1.0, 0.0))
                .expect("moves"),
        );
        assert!(
            !zero_thickness_contacts(&body, &tol)
                .expect("decided")
                .is_empty()
        );
        assert!(!repair_identity_copies(&mut body, &tol));
        assert!(
            !zero_thickness_contacts(&body, &tol)
                .expect("decided")
                .is_empty()
        );
        let mut lone = BRep::unit_cube(tol).expect("cube");
        assert!(!repair_identity_copies(&mut lone, &tol));
    }

    /// The same two cubes already glued along their edge hold no
    /// coincident copies, only a ring of four fins: the neighbourhoods
    /// report it (W5). The retired copy trigger looked only where copies
    /// coincide and read this body as touching nowhere.
    #[test]
    fn a_contact_held_in_the_topology_is_found_without_copies() {
        let tol = Tolerance::default();
        let mut body = BRep::unit_cube(tol).expect("cube");
        body.append_body(
            &BRep::unit_cube(tol)
                .expect("cube")
                .transform(&Transform3::translation(1.0, 1.0, 0.0))
                .expect("moves"),
        );
        body.glue_coincident().expect("glues");
        let found = zero_thickness_findings(&body, &tol);
        assert!(
            found.iter().any(|(c, _)| c.kind == ContactKind::Edge),
            "the glued edge is a contact: {found:?}"
        );
    }

    /// Negative control (W6.4): two cubes touching along an edge as
    /// coincident copies are a contact only once the glue makes the
    /// copies one ring; with the glue off the topology holds no contact.
    #[test]
    fn coincident_copies_are_a_contact_only_through_the_glue() {
        use popkern_core::mechanism::{Mechanism, with_disabled};
        let tol = Tolerance::default();
        let mut body = BRep::unit_cube(tol).expect("cube");
        body.append_body(
            &BRep::unit_cube(tol)
                .expect("cube")
                .transform(&Transform3::translation(1.0, 1.0, 0.0))
                .expect("moves"),
        );
        let found = zero_thickness_findings(&body, &tol);
        assert!(
            found.iter().any(|(c, _)| c.kind == ContactKind::Edge),
            "the copies glue into a contact edge: {found:?}"
        );
        let without = with_disabled(&[Mechanism::CoincidentGlueBeforeContacts], || {
            zero_thickness_findings(&body, &tol)
        });
        assert!(
            without.is_empty(),
            "without the glue the copies read as no contact: {without:?}"
        );
    }
}
