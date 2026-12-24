//! Names of a blended body matched against the body it was made of, as
//! naming schemes 1 to 8 gave them: only a document stored under one of
//! those is named this way, every other result from its history
//! (`popkern_core::naming_from_history`).
//!
//! Faces: a surviving face is `Modified` with its old name as
//! ancestor, a new blend face is `Generated`. Edges and vertices
//! follow the boolean rule (PK-386) with one refinement: an output
//! edge that lies on an input edge's carrier — collinear for straight
//! edges, coincident midpoint otherwise — is `Modified` with that
//! ancestor even when the blend shortened it (a fillet trims every
//! edge that meets the blended one), and the strip rims, rails and
//! cap edges are `Lateral` edges / `Junction` vertices of this
//! operation. Every edge and vertex of the served body carries a
//! name, so scripts can select after a blend and documents can spell
//! the result.

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::naming::{EntityName, EntityRole, Minting, RoleCategory};
use popkern_core::naming_criteria::{
    CurveType, GeometricCriteria, capture_edge, capture_face, capture_vertex,
};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// An input edge: name (or a placeholder for unnamed input), midpoint,
/// tangent, length, and whether it is straight.
pub struct EdgeSnapshot {
    name: EntityName,
    midpoint: Point3,
    tangent: Vec3,
    length: f64,
    straight: bool,
}

/// An input vertex: name (or placeholder) and position.
pub struct VertexSnapshot {
    name: EntityName,
    position: Point3,
}

/// Everything the naming pass needs from the body before a blend.
pub struct PreOperationSnapshot {
    /// Face handles present before the operation.
    faces: popkern_math::hash::FastHashSet<FaceHandle>,
    edges: Vec<EdgeSnapshot>,
    vertices: Vec<VertexSnapshot>,
}

fn placeholder(category: RoleCategory, index: usize) -> EntityName {
    EntityName {
        operation: popkern_core::naming::OperationId(0),
        role: EntityRole {
            category,
            index: index as u32,
        },
        ancestors: Vec::new(),
    }
}

impl PreOperationSnapshot {
    /// Snapshot faces, edges, and vertices of the input body.
    pub fn capture(brep: &BRep) -> PreOperationSnapshot {
        let faces = brep.faces.keys().collect();
        let edges = brep
            .edges
            .iter()
            .enumerate()
            .filter_map(|(i, (eh, edge))| {
                let criteria = capture_edge(brep, eh)?;
                let name = edge
                    .name
                    .and_then(|nid| brep.name_pool.get(nid).cloned())
                    .unwrap_or_else(|| placeholder(RoleCategory::Lateral, i));
                Some(EdgeSnapshot {
                    name,
                    midpoint: criteria.midpoint,
                    tangent: criteria.tangent,
                    length: criteria.length,
                    straight: matches!(criteria.curve_type, CurveType::Line),
                })
            })
            .collect();
        let vertices = brep
            .vertices
            .iter()
            .enumerate()
            .filter_map(|(i, (vh, vertex))| {
                let criteria = capture_vertex(brep, vh)?;
                let name = vertex
                    .name
                    .and_then(|nid| brep.name_pool.get(nid).cloned())
                    .unwrap_or_else(|| placeholder(RoleCategory::Junction, i));
                Some(VertexSnapshot {
                    name,
                    position: criteria.position,
                })
            })
            .collect();
        PreOperationSnapshot {
            faces,
            edges,
            vertices,
        }
    }
}

/// Assign stable names to the faces produced by a fillet or chamfer
/// operation (surviving faces `Modified`, new faces `Generated`).
fn assign_fillet_names(
    brep: &mut BRep,
    minting: Minting,
    pre_faces: &popkern_math::hash::FastHashSet<FaceHandle>,
) {
    let post_faces: Vec<FaceHandle> = brep.faces.keys().collect();
    let mut gen_idx: u32 = 0;
    let mut mod_idx: u32 = 0;
    for fh in &post_faces {
        if pre_faces.contains(fh) {
            let ancestors: Vec<_> = brep.faces[*fh].name.into_iter().collect();
            let new_name = EntityName {
                operation: minting.operation,
                role: EntityRole {
                    category: RoleCategory::Modified,
                    index: mod_idx,
                },
                ancestors,
            };
            let criteria = capture_face(brep, *fh).map(GeometricCriteria::Face);
            let name_id = brep.name_pool.intern(new_name, criteria);
            brep.set_face_name(*fh, Some(name_id));
            mod_idx += 1;
        } else {
            let new_name = EntityName {
                operation: minting.operation,
                role: EntityRole {
                    category: RoleCategory::Generated,
                    index: gen_idx,
                },
                ancestors: Vec::new(),
            };
            let criteria = capture_face(brep, *fh).map(GeometricCriteria::Face);
            let name_id = brep.name_pool.intern(new_name, criteria);
            brep.set_face_name(*fh, Some(name_id));
            gen_idx += 1;
        }
    }
}

/// Name every face, edge and vertex of `result`, `input` blended, by
/// matching: its faces by their handles, its edges and vertices by where
/// they lie.
pub fn name_by_matching(result: &mut BRep, input: &BRep, minting: Minting, tol: &Tolerance) {
    let pre = PreOperationSnapshot::capture(input);
    assign_fillet_names(result, minting, &pre.faces);
    assign_output_edge_vertex_names(result, minting, &pre, tol);
}

/// Distance from `point` to the infinite line through `origin` along
/// the unit `direction`.
fn line_distance(point: &Point3, origin: &Point3, direction: &Vec3) -> f64 {
    let d = *point - *origin;
    let along = d.dot(direction);
    (d - *direction * along).length()
}

/// The input edge an output edge continues, if any: same carrier and
/// within the input's extent.
fn matching_input<'a>(
    inputs: &'a [EdgeSnapshot],
    midpoint: &Point3,
    tangent: &Vec3,
    straight: bool,
    band: f64,
) -> Option<&'a EdgeSnapshot> {
    inputs
        .iter()
        .filter(|input| {
            let parallel = input.tangent.dot(tangent).abs() > 0.999;
            if !parallel {
                return false;
            }
            let within_extent = midpoint.distance_to(&input.midpoint) <= input.length * 0.5 + band;
            if straight && input.straight {
                line_distance(midpoint, &input.midpoint, &input.tangent) < band && within_extent
            } else {
                midpoint.distance_to(&input.midpoint) < band
            }
        })
        .min_by(|a, b| {
            midpoint
                .distance_to(&a.midpoint)
                .partial_cmp(&midpoint.distance_to(&b.midpoint))
                .unwrap_or(std::cmp::Ordering::Equal)
        })
}

/// Name every edge and vertex of a served body (fillet, chamfer, or
/// — through `popkern-shell` — shell/offset): survivors `Modified`
/// with their ancestor, the rest `Lateral` / `Junction`.
pub fn assign_output_edge_vertex_names(
    brep: &mut BRep,
    minting: Minting,
    pre: &PreOperationSnapshot,
    tol: &Tolerance,
) {
    let band = tol.linear() * 100.0;
    let (mut mod_e, mut gen_e, mut mod_v, mut gen_v) = (0u32, 0u32, 0u32, 0u32);
    let edge_handles: Vec<_> = brep.edges.keys().collect();
    for eh in edge_handles {
        let Some(criteria) = capture_edge(brep, eh) else {
            continue;
        };
        let straight = matches!(criteria.curve_type, CurveType::Line);
        let matched = matching_input(
            &pre.edges,
            &criteria.midpoint,
            &criteria.tangent,
            straight,
            band,
        )
        .map(|input| input.name.clone());
        let new_name = match matched {
            Some(input_name) => {
                let ancestor = brep
                    .name_pool
                    .find(&input_name)
                    .unwrap_or_else(|| brep.name_pool.intern(input_name.clone(), None));
                let name = EntityName {
                    operation: minting.operation,
                    role: EntityRole {
                        category: RoleCategory::Modified,
                        index: mod_e,
                    },
                    ancestors: vec![ancestor],
                };
                mod_e += 1;
                name
            }
            None => {
                let name = EntityName {
                    operation: minting.operation,
                    role: EntityRole {
                        category: RoleCategory::Lateral,
                        index: gen_e,
                    },
                    ancestors: Vec::new(),
                };
                gen_e += 1;
                name
            }
        };
        let id = brep
            .name_pool
            .intern(new_name, Some(GeometricCriteria::Edge(criteria)));
        brep.set_edge_name(eh, Some(id));
    }
    let vertex_handles: Vec<_> = brep.vertices.keys().collect();
    for vh in vertex_handles {
        let Some(criteria) = capture_vertex(brep, vh) else {
            continue;
        };
        let matched = pre
            .vertices
            .iter()
            .filter(|input| criteria.position.distance_to(&input.position) < band)
            .min_by(|a, b| {
                criteria
                    .position
                    .distance_to(&a.position)
                    .partial_cmp(&criteria.position.distance_to(&b.position))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|input| input.name.clone());
        let new_name = match matched {
            Some(input_name) => {
                let ancestor = brep
                    .name_pool
                    .find(&input_name)
                    .unwrap_or_else(|| brep.name_pool.intern(input_name.clone(), None));
                let name = EntityName {
                    operation: minting.operation,
                    role: EntityRole {
                        category: RoleCategory::Modified,
                        index: mod_v,
                    },
                    ancestors: vec![ancestor],
                };
                mod_v += 1;
                name
            }
            None => {
                let name = EntityName {
                    operation: minting.operation,
                    role: EntityRole {
                        category: RoleCategory::Junction,
                        index: gen_v,
                    },
                    ancestors: Vec::new(),
                };
                gen_v += 1;
                name
            }
        };
        let id = brep
            .name_pool
            .intern(new_name, Some(GeometricCriteria::Vertex(criteria)));
        brep.set_vertex_name(vh, Some(id));
    }
}
