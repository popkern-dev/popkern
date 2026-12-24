//! Arc-join construction: rolling-ball strips along gap edges, sphere
//! window caps at gap corners (design §5 Stage 3a, PK-325).
//!
//! All topology edits go through Euler operators (each transactional
//! with its own candidate-verify-commit): per gap edge two `mef`s build
//! a bigon strip on each side and one `kef` merges them into a
//! rail-bounded strip; per gap corner `split_vertex` peels each face
//! run to its offset corner (the connectors ARE the sphere arcs),
//! `mef`s close the detours into cap triangles and `kef`s dissolve the
//! interior connectors, leaving one k-gon sphere window. Closed gap
//! edges (cylinder rims, lens rims, bore rims) are `split_edge`-split
//! once and join the general path (their k=2 vertices need one split
//! and no cap).

use popkern_math::hash::FastHashMap as HashMap;
use std::collections::{BTreeMap, BTreeSet};

use crate::arc_join_geometry::{great_arc, offset_rail, strip_surface, surface_geo_normal};
use crate::curved_recompute::project_to_surface;
use crate::error::{JoinDecline, ShellError};
use crate::join_classification::{GapEdge, JoinPlan};
use crate::skin_map::{JoinKind, JoinRecord, SkinMap};
use crate::types::JoinStyle;
use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};
use popkern_core::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, VertexHandle};

/// Construct all arc joins on one skin. Returns the join provenance
/// records; declines transactionally (the caller's input body is
/// untouched — the skin is a pipeline-internal clone).
///
/// # Errors
///
/// [`ShellError::JoinFailed`] when any gap edge or corner cannot be
/// served (spindle torus, antipodal arcs, projection ambiguity);
/// [`ShellError::Core`] on Euler-operator postcondition failures.
pub(crate) fn construct_arc_joins(
    skin: &mut BRep,
    plan: &JoinPlan,
    offset_surfaces: &HashMap<FaceHandle, SurfaceGeometry>,
    skin_map: &SkinMap,
    outer: &BRep,
    tolerance: &Tolerance,
) -> Result<ArcJoinOutcome, ShellError> {
    let mut outcome = ArcJoinOutcome::default();
    if plan.effective != JoinStyle::Arc {
        return Ok(outcome);
    }
    // Dilated cone-apex sphere caps (PK-326) are independent of gap
    // edges — a cone body may have none left after downgrades but the
    // apex class is per-face.
    let (apex_records, served_apexes) = crate::arc_join_apex::construct_cone_apex_caps(
        skin,
        offset_surfaces,
        skin_map,
        outer,
        tolerance,
    )
    .map_err(|mechanism| ShellError::Topology(format!("cone apex cap failed: {mechanism}")))?;
    outcome.records.extend(apex_records.iter().cloned());
    outcome.served_apexes = served_apexes;
    if plan.gap_edges.is_empty() {
        crate::skin_map::state_joins(skin, outer, &outcome.records);
        crate::arc_join_verify::verify_join_faces(skin, &outcome.records, 0.0, tolerance)?;
        return Ok(outcome);
    }
    let reverse_vertex = skin_map.reverse_vertex_map();
    let reverse_face = skin_map.reverse_face_map();
    let reverse_edge = skin_map.reverse_edge_map();

    // Split closed gap edges so every gap edge has two
    // distinct endpoints and every loop has at least two half-edges.
    let mut gap_edges: BTreeMap<EdgeHandle, GapEdge> = plan.gap_edges.clone();
    let mut classes = plan.classes.clone();
    let closed: Vec<EdgeHandle> = gap_edges
        .keys()
        .copied()
        .filter(|eh| edge_is_closed(skin, *eh))
        .collect();
    for eh in closed {
        let gap = gap_edges[&eh].clone();
        let split = skin.split_edge(eh, 0.5)?;
        gap_edges.insert(split.edge_a, gap.clone());
        gap_edges.insert(split.edge_b, gap);
        classes.insert(split.edge_a, crate::join_classification::EdgeJoinClass::Gap);
        classes.insert(split.edge_b, crate::join_classification::EdgeJoinClass::Gap);
    }

    // Strips.
    let mut declines: Vec<JoinDecline> = Vec::new();
    let mut records: Vec<JoinRecord> = Vec::new();
    let mut strip_sources: BTreeMap<FaceHandle, EdgeHandle> = BTreeMap::new();
    let mut corner_vertices: BTreeSet<VertexHandle> = BTreeSet::new();
    let mut rail_deviation = 0.0f64;

    for (eh, gap) in &gap_edges {
        let Some(clone_curve) = skin.edges.get(*eh).and_then(|e| e.curve.clone()) else {
            declines.push(decline(
                gap,
                "gap edge carries no curve to anchor the canal on",
            ));
            continue;
        };
        let off1 = &offset_surfaces[&gap.outer_face1];
        let off2 = &offset_surfaces[&gap.outer_face2];
        let original = |f: FaceHandle| {
            outer
                .faces
                .get(f)
                .and_then(|fd| fd.surface.as_ref())
                .map(|s| &s.geometry)
        };
        let Some((rail1, dev1)) =
            offset_rail(&clone_curve, off1, original(gap.outer_face1), tolerance)
        else {
            declines.push(decline(
                gap,
                "rail projection onto the first offset surface failed",
            ));
            continue;
        };
        let Some((rail2, dev2)) =
            offset_rail(&clone_curve, off2, original(gap.outer_face2), tolerance)
        else {
            declines.push(decline(
                gap,
                "rail projection onto the second offset surface failed",
            ));
            continue;
        };
        rail_deviation = rail_deviation.max(dev1).max(dev2);
        let surface = match strip_surface(
            &clone_curve,
            gap.ball_radius,
            off1,
            off2,
            &rail1,
            &rail2,
            tolerance,
        ) {
            Ok(s) => s,
            Err(mechanism) => {
                declines.push(decline(gap, &mechanism));
                continue;
            }
        };

        // Surgery: bigon strip on each side, then merge across the
        // original edge.
        let h1 = skin.edges[*eh].half_edge;
        let h1_next = skin.half_edges[h1].next;
        let res1 = skin.mef(h1, h1_next)?;
        let h2 = skin.require_mate(h1)?;
        let h2_next = skin.half_edges[h2].next;
        let res2 = skin.mef(h2, h2_next)?;
        skin.kef(h1)?;

        skin.set_edge_curve(res1.edge, Some(rail1));
        skin.set_edge_curve(res2.edge, Some(rail2));

        // The strip face survives as res1.face; measure its orientation
        // flag against the first face's flag-honest normal at the rail
        // contact (the pair is G1-tangent there).
        let mid_t = 0.5 * (clone_curve.t_start + clone_curve.t_end);
        let p_mid = clone_curve.geometry.point_at(mid_t);
        let Some(orientation) = strip_orientation(skin, res1.face, &surface, off1, &p_mid) else {
            declines.push(decline(gap, SIDE_UNTOLD));
            continue;
        };
        skin.set_face_surface(
            res1.face,
            Some(SurfaceOnFace {
                geometry: surface,
                orientation,
            }),
        );

        let v_a = skin.half_edges[skin.edges[res1.edge].half_edge].origin;
        let v_b = skin.half_edges
            [skin.half_edges[skin.edges[res1.edge].half_edge].require_mate()?]
        .origin;
        corner_vertices.insert(v_a);
        corner_vertices.insert(v_b);
        strip_sources.insert(res1.face, gap.outer_edge);
        records.push(JoinRecord {
            kind: JoinKind::PipeFill {
                source_edge: gap.outer_edge,
            },
            face: res1.face,
        });
    }

    if !declines.is_empty() {
        return Err(ShellError::JoinFailed {
            style: JoinStyle::Arc,
            declines,
        });
    }

    // Corners. Mixed corners schedule curve re-trims that run
    // only after EVERY corner has been peeled (far endpoints of shared
    // rails belong to other corners).
    let strip_faces: BTreeSet<FaceHandle> = strip_sources.keys().copied().collect();
    let mut retrim: BTreeSet<EdgeHandle> = BTreeSet::new();
    let mut rim_splits: Vec<(VertexHandle, VertexHandle)> = Vec::new();
    for v in corner_vertices {
        match crate::arc_join_corner::construct_corner(
            skin,
            v,
            &strip_faces,
            &classes,
            offset_surfaces,
            &reverse_vertex,
            &reverse_face,
            &reverse_edge,
            outer,
            tolerance,
            &mut retrim,
            &mut rim_splits,
        ) {
            Ok(Some(cap_face)) => {
                let source_vertex = reverse_vertex.get(&v).copied();
                records.push(JoinRecord {
                    kind: JoinKind::SphereFill { source_vertex },
                    face: cap_face,
                });
            }
            Ok(None) => {}
            Err(mechanism) => {
                return Err(ShellError::JoinFailed {
                    style: JoinStyle::Arc,
                    declines: vec![JoinDecline {
                        edge: reverse_vertex
                            .get(&v)
                            .and_then(|ov| first_edge_at(outer, *ov))
                            .unwrap_or_default(),
                        mechanism: format!("corner construction failed: {mechanism}"),
                        arc_alternative: false,
                    }],
                });
            }
        }
    }

    // Mixed-corner re-trims (all endpoint vertices final).
    // A free-rim edge may still carry its STALE clone curve here: the
    // Stage-2 parallel-map arm declines when an endpoint vertex sits
    // off the offset surface, which is exactly the state a boundary
    // corner's retained-sector position creates. Rebuild such curves
    // as the clone's offset image (the rail map), then re-trim.
    for eh in retrim {
        let result = crate::arc_join_corner_mixed::retrim_edge_to_vertices(skin, eh, tolerance)
            .or_else(|first_mechanism| {
                if !crate::arc_join_verify::rebuild_rim_edge_curve(
                    skin,
                    eh,
                    offset_surfaces,
                    skin_map,
                    tolerance,
                ) {
                    return Err(first_mechanism);
                }
                crate::arc_join_corner_mixed::retrim_edge_to_vertices(skin, eh, tolerance)
            });
        result.map_err(|mechanism| ShellError::JoinFailed {
            style: JoinStyle::Arc,
            declines: vec![JoinDecline {
                edge: eh,
                mechanism: format!("mixed-corner re-trim failed: {mechanism}"),
                arc_alternative: false,
            }],
        })?;
    }

    // Rim splits in OUTER-body terms (the assembly's wall pairing
    // needs the split vertices mapped to the original rim corner).
    for (new_v, corner_v) in rim_splits {
        if let Some(&outer_v) = reverse_vertex.get(&corner_v) {
            outcome.rim_splits.push((new_v, outer_v));
        }
    }

    // Geometric postconditions — every join-face boundary
    // curve must end at its vertices and lie on the join surface.
    outcome.records.extend(records);
    crate::skin_map::state_joins(skin, outer, &outcome.records);
    crate::arc_join_verify::verify_join_faces(skin, &outcome.records, rail_deviation, tolerance)?;

    Ok(outcome)
}

/// What the arc-join construction produced on one skin.
#[derive(Debug, Clone, Default)]
pub(crate) struct ArcJoinOutcome {
    /// Join faces constructed (strips, sphere windows, apex caps).
    pub records: Vec<JoinRecord>,
    /// OUTER apex vertices whose `ConeApexSharp` warning is retired.
    pub served_apexes: std::collections::BTreeSet<VertexHandle>,
    /// Rim-corner splits: (new SKIN vertex, OUTER body rim vertex) —
    /// the assembly maps both arc endpoints to the same partner-skin
    /// image when pairing free-rim walls.
    pub rim_splits: Vec<(VertexHandle, VertexHandle)>,
}

fn decline(gap: &GapEdge, mechanism: &str) -> JoinDecline {
    JoinDecline {
        edge: gap.outer_edge,
        mechanism: mechanism.to_string(),
        arc_alternative: false,
    }
}

fn edge_is_closed(skin: &BRep, eh: EdgeHandle) -> bool {
    let Some(edge) = skin.edges.get(eh) else {
        return false;
    };
    let Some(he) = skin.half_edges.get(edge.half_edge) else {
        return false;
    };
    let Some(twin) = he.mate().and_then(|m| skin.half_edges.get(m)) else {
        return false;
    };
    he.origin == twin.origin
}

/// Why a join declines when no neighbour tells its material side.
pub(crate) const SIDE_UNTOLD: &str =
    "no neighbour across a tangent boundary tells the join face's material side";

/// Whether two faces' normals at a tangent contact point the same way.
/// `None` when they are not near parallel: the contact is not tangent
/// there and one normal says nothing of the other's side.
fn same_side(a: &Vec3, b: &Vec3) -> Option<bool> {
    let cos = a.normalized()?.dot(&b.normalized()?);
    (cos.abs() > std::f64::consts::FRAC_1_SQRT_2).then_some(cos > 0.0)
}

fn first_edge_at(outer: &BRep, vh: VertexHandle) -> Option<EdgeHandle> {
    let anchor = outer.vertices.get(vh)?.outgoing;
    outer.half_edges.get(anchor).map(|he| he.edge)
}

/// Orientation flag for a strip: its flag-honest normal must agree with
/// the adjacent offset face's flag-honest normal at the (G1-tangent)
/// rail contact.
fn strip_orientation(
    skin: &BRep,
    strip_face: FaceHandle,
    strip_surface: &SurfaceGeometry,
    off1: &SurfaceGeometry,
    p_mid: &Point3,
) -> Option<bool> {
    let q1 = project_to_surface(off1, p_mid)?;
    let n_strip_geo = surface_geo_normal(strip_surface, &q1)?;
    let n_face_geo = surface_geo_normal(off1, &q1)?;
    // Find the skin face carrying off1's geometry (the neighbor across
    // rail1) to read its orientation flag: it is the face of the loop
    // holding the twin of the strip's rail1 half-edge.
    let flag = neighbor_flag(skin, strip_face)?;
    let n_face_flag = if flag { n_face_geo } else { n_face_geo * -1.0 };
    same_side(&n_strip_geo, &n_face_flag)
}

/// The orientation flag of the offset face on side 1 of the strip: walk
/// the strip's loop and read the first neighbor whose face is not the
/// strip itself.
fn neighbor_flag(skin: &BRep, strip_face: FaceHandle) -> Option<bool> {
    across_boundary(skin, strip_face)
        .find_map(|(_, nb)| skin.faces.get(nb)?.surface.as_ref())
        .map(|s| s.orientation)
}

/// Each edge of `face`'s outer loop with the other face across it, in
/// loop order; a free rim or an edge the face meets itself along has none.
fn across_boundary(
    skin: &BRep,
    face: FaceHandle,
) -> impl Iterator<Item = (EdgeHandle, FaceHandle)> + '_ {
    let start = skin
        .faces
        .get(face)
        .and_then(|f| skin.loops.get(f.outer_loop))
        .map(|l| l.half_edge);
    std::iter::successors(start, move |&h| {
        let next = skin.half_edges.get(h)?.next;
        (Some(next) != start).then_some(next)
    })
    .take(skin.half_edges.len())
    .filter_map(move |h| {
        let he = skin.half_edges.get(h)?;
        let mate = skin.half_edges.get(he.mate()?)?;
        let nb = skin.loops.get(mate.loop_)?.face;
        (nb != face).then_some((he.edge, nb))
    })
}

/// Shared helper for corner construction: the offset corner position of
/// an original point on a face's offset surface.
pub(crate) fn offset_corner_position(
    offset_surfaces: &HashMap<FaceHandle, SurfaceGeometry>,
    outer_face: FaceHandle,
    p_orig: &Point3,
) -> Option<(Point3, f64)> {
    let off = offset_surfaces.get(&outer_face)?;
    let q = project_to_surface(off, p_orig)?;
    let r = q.distance_to(p_orig);
    Some((q, r))
}

/// Author the great-circle arc curve for a cap-boundary edge from its
/// current vertex positions.
pub(crate) fn author_corner_arc(
    skin: &mut BRep,
    edge: EdgeHandle,
    center: Point3,
    radius: f64,
    tolerance: &Tolerance,
) -> Result<(), String> {
    let he = skin.edges[edge].half_edge;
    let a = skin.vertices[skin.half_edges[he].origin].position;
    let twin = skin.half_edges[he]
        .require_mate()
        .map_err(|e| e.to_string())?;
    let b = skin.vertices[skin.half_edges[twin].origin].position;
    let arc: CurveOnEdge = great_arc(center, radius, a, b, tolerance)
        .ok_or_else(|| "corner arc endpoints are antipodal or degenerate".to_string())?;
    skin.set_edge_curve(edge, Some(arc));
    Ok(())
}

/// Measured orientation for a sphere cap: agree with an adjacent strip
/// (tangent across the shared arc). `None` when no neighbour tells it.
pub(crate) fn cap_orientation(
    skin: &BRep,
    cap_face: FaceHandle,
    sphere: &SurfaceGeometry,
) -> Option<bool> {
    across_boundary(skin, cap_face).find_map(|(edge, nb)| {
        let nb = skin.faces.get(nb)?.surface.as_ref()?;
        let curve = skin.edges.get(edge)?.curve.as_ref()?;
        let mid = curve.geometry.point_at(0.5 * (curve.t_start + curve.t_end));
        let cap_normal = surface_geo_normal(sphere, &mid)?;
        let nb_normal = surface_geo_normal(&nb.geometry, &mid)?;
        Some(same_side(&cap_normal, &nb_normal)? == nb.orientation)
    })
}

#[cfg(test)]
#[path = "arc_join_tests.rs"]
mod tests;
