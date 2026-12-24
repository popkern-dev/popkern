//! A body as it is read back (PK-1102): every serialized field of
//! [`BRep`], so a body written before regions were stored (faces with
//! one `shell`, shells owned by a `solid`, a `solids` arena) loads with
//! its regions derived ([`BRep::derive_regions`]). Unknown fields are
//! refused, so a field added to `BRep` without one here fails the
//! round-trip test rather than being dropped on load; retired fields
//! are named and ignored.

use popkern_math::hash::FastHashMap as HashMap;
use std::collections::BTreeMap;

use serde::Deserialize;
use serde::de::IgnoredAny;

use crate::geometry::edge_triple::BoundarySide;
use crate::geometry::pcurve::Pcurve;
use crate::naming::{NamePool, OperationLabels};
use crate::tolerance::Tolerance;
use crate::topology::brep_face_use_trim_storage::FaceUseTrimKey;
use crate::topology::entity_table::EntityTable;
use crate::topology::*;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct StoredBRep {
    vertices: EntityTable<VertexHandle, Vertex>,
    half_edges: EntityTable<HalfEdgeHandle, HalfEdge>,
    edges: EntityTable<EdgeHandle, Edge>,
    loops: EntityTable<LoopHandle, Loop>,
    faces: EntityTable<FaceHandle, Face>,
    shells: EntityTable<ShellHandle, Shell>,
    #[serde(alias = "solids")]
    regions: EntityTable<RegionHandle, Region>,
    #[serde(default)]
    outside: RegionHandle,
    /// Retired (FD3): a body's own resolution. A stored value coarser
    /// than the kernel's becomes explicit stamps on the entities that
    /// read it by default, so no sloppiness is lost.
    #[serde(default)]
    tolerance: Option<Tolerance>,
    #[serde(default)]
    name_pool: NamePool,
    #[serde(default)]
    operation_labels: OperationLabels,
    #[serde(default = "BRep::default_max_imprecision")]
    max_imprecision: f64,
    #[serde(default)]
    tolerance_contract: u32,
    #[serde(default, with = "super::serde_handle_map")]
    surface_boundary_hints: HashMap<HalfEdgeHandle, BoundarySide>,
    #[serde(default, with = "super::serde_handle_map")]
    surface_boundary_declines: HashMap<HalfEdgeHandle, SurfaceBoundaryHintDecline>,
    #[serde(default)]
    surface_boundary_audit_events: Vec<SurfaceBoundaryAuditEvent>,
    #[serde(default)]
    face_use_pcurves: BTreeMap<FaceUseTrimKey, Pcurve>,
    /// Retired (PK-1115): the recorded contacts of manifold pieces that
    /// touched in one body; touching pieces are one general body, their
    /// contacts in its topology, or separate bodies.
    #[serde(default, rename = "topology_contacts")]
    _topology_contacts: IgnoredAny,
    /// Retired: the recorded free-edge set, read off the fin rings now.
    #[serde(default, rename = "boundary_edges")]
    _boundary_edges: IgnoredAny,
    /// Retired: the side map of non-manifold edges, stored on the fins'
    /// rings now.
    #[serde(default, rename = "nonmanifold_radial")]
    _nonmanifold_radial: IgnoredAny,
}

impl From<StoredBRep> for BRep {
    fn from(s: StoredBRep) -> Self {
        let mut b = BRep::new();
        b.vertices = s.vertices;
        b.half_edges = s.half_edges;
        b.edges = s.edges;
        b.loops = s.loops;
        b.faces = s.faces;
        b.shells = s.shells;
        b.regions = s.regions;
        b.outside = s.outside;
        b.name_pool = s.name_pool;
        b.operation_labels = s.operation_labels;
        b.max_imprecision = s.max_imprecision;
        b.surface_boundary_hints = s.surface_boundary_hints;
        b.surface_boundary_declines = s.surface_boundary_declines;
        b.surface_boundary_audit_events = s.surface_boundary_audit_events;
        b.face_use_pcurves = s.face_use_pcurves;
        b.derive_regions();
        if let Some(stored) = s.tolerance {
            b.stamp_defaults_at(stored.linear());
        }
        b.tolerance_contract = s.tolerance_contract;
        b.settle_legacy_tolerances();
        b
    }
}
