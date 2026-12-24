//! Names of a shell result as naming schemes 1 to 8 gave them (only a
//! document stored under one of those is named this way, every other
//! result from its history, `popkern_core::naming_from_history`), via
//! EXACT face provenance
//! (PK-328): the `SkinMap`/`ShellAssemblyMaps` handle chain replaces
//! PK-325's centroid-proximity matching, which could not match a skin
//! displaced by any real thickness (measured: the moved skin of every
//! default-tolerance shell fell through to ancestor-less `Generated`
//! because the match radius was `100·tol` while the displacement was
//! the wall thickness).
//!
//! Roles: faces that CONTINUE a source face (the un-moved outer skin
//! for classic shells; the outward-moved skin for midplane) are
//! `Modified` with the source face as ancestor; the moved void skin's
//! faces are `Generated` with the source face as ancestor (a new face
//! derived from it); join faces are `Generated` with the gap edge /
//! corner vertex as ancestor; side walls and trim-created faces are
//! plain `Generated`. Result handles that died in the trim stage are
//! simply absent from the final body and skipped.

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::naming::{EntityName, EntityRole, Minting, OperationId, RoleCategory};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::skin_map::JoinKind;
use crate::{ShellDirection, ShellError, ShellOptions, ShellResult};

/// Exact face provenance of a served shell/offset body, filled by
/// `shell_impl`/`midplane_shell_impl` after assembly (handles are
/// final from assembly on; trim-stage deletions are checked at
/// assignment time).
#[derive(Debug, Default, Clone)]
pub(crate) struct ShellProvenance {
    /// Result faces that continue a source face → that source face.
    pub modified: Vec<(FaceHandle, FaceHandle)>,
    /// Result faces offset from a source face (the moved skin) → that
    /// source face.
    pub offset: Vec<(FaceHandle, FaceHandle)>,
    /// Join faces → the source entity's name (gap edge for strips,
    /// corner vertex for sphere caps), resolved at capture; `None`
    /// when the source entity is unnamed or synthesized (rim-split
    /// midpoints).
    pub joins: Vec<(FaceHandle, Option<EntityName>)>,
}

impl ShellProvenance {
    /// Sort every list by result handle: the fill sites iterate
    /// `HashMap`s, and downstream consumers deserve a deterministic
    /// record.
    pub(crate) fn sort(&mut self) {
        self.modified.sort_by_key(|&(res, _)| res);
        self.offset.sort_by_key(|&(res, _)| res);
        self.joins.sort_by_key(|&(res, _)| res);
    }
}

/// Resolve the source entity name a join face descends from: the gap
/// edge for pipe strips, the corner vertex for sphere fills.
pub(crate) fn join_source_name(source: &BRep, kind: JoinKind) -> Option<EntityName> {
    match kind {
        JoinKind::PipeFill { source_edge } => source
            .edges
            .get(source_edge)
            .and_then(|e| e.name)
            .and_then(|id| source.name_pool.get(id))
            .cloned(),
        JoinKind::SphereFill { source_vertex } => source_vertex
            .and_then(|vh| source.vertices.get(vh))
            .and_then(|v| v.name)
            .and_then(|id| source.name_pool.get(id))
            .cloned(),
    }
}

/// Ancestry role of one result face, resolved from the provenance.
enum FaceRole<'a> {
    Modified(FaceHandle),
    OffsetFrom(FaceHandle),
    Join(&'a Option<EntityName>),
}

/// Assign stable names to the faces of a shell/offset result from the
/// exact provenance record. Faces without a provenance entry (side
/// walls, corner sectors, trim-created caps) become plain `Generated`.
pub(crate) fn assign_shell_names(
    result: &mut BRep,
    minting: Minting,
    source: &BRep,
    provenance: &ShellProvenance,
) {
    use popkern_core::naming_criteria::{GeometricCriteria, capture_face};

    // Source-face names: the input's own name where one exists, else a
    // stable positional placeholder (pre-history bodies) — the same
    // fallback the heuristic used, keyed by source iteration index.
    let mut source_names: HashMap<FaceHandle, EntityName> = HashMap::default();
    for (i, (fh, face)) in source.faces.iter().enumerate() {
        let name = face
            .name
            .and_then(|id| source.name_pool.get(id))
            .cloned()
            .unwrap_or(EntityName {
                operation: OperationId(0),
                role: EntityRole {
                    category: RoleCategory::Generated,
                    index: i as u32,
                },
                ancestors: Vec::new(),
            });
        source_names.insert(fh, name);
    }

    let mut roles: HashMap<FaceHandle, FaceRole<'_>> = HashMap::default();
    for &(res, src) in &provenance.modified {
        roles.insert(res, FaceRole::Modified(src));
    }
    for &(res, src) in &provenance.offset {
        roles.insert(res, FaceRole::OffsetFrom(src));
    }
    for (res, name) in &provenance.joins {
        roles.insert(*res, FaceRole::Join(name));
    }

    let post_faces: Vec<FaceHandle> = result.faces.keys().collect();
    let mut gen_idx: u32 = 0;
    let mut mod_idx: u32 = 0;
    for fh in post_faces {
        let Some(fc) = capture_face(result, fh) else {
            continue;
        };
        let (category, ancestor) = match roles.get(&fh) {
            Some(FaceRole::Modified(src)) => {
                (RoleCategory::Modified, source_names.get(src).cloned())
            }
            Some(FaceRole::OffsetFrom(src)) => {
                (RoleCategory::Generated, source_names.get(src).cloned())
            }
            Some(FaceRole::Join(name)) => (RoleCategory::Generated, (*name).clone()),
            None => (RoleCategory::Generated, None),
        };
        let ancestors = match ancestor {
            Some(a) => vec![result.name_pool.intern(a, None)],
            None => Vec::new(),
        };
        let index = if category == RoleCategory::Modified {
            let i = mod_idx;
            mod_idx += 1;
            i
        } else {
            let i = gen_idx;
            gen_idx += 1;
            i
        };
        let new_name = EntityName {
            operation: minting.operation,
            role: EntityRole { category, index },
            ancestors,
        };
        let new_id = result
            .name_pool
            .intern(new_name, Some(GeometricCriteria::Face(fc)));
        result.set_face_name(fh, Some(new_id));
    }
}

/// [`shell`], its body named by matching it against `brep`, for a document
/// stored under naming scheme 1 to 8.
///
/// # Errors
///
/// As [`shell`].
#[allow(clippy::too_many_arguments)]
pub fn shell_by_matching(
    brep: &BRep,
    thickness: f64,
    direction: ShellDirection,
    removed_faces: &[FaceHandle],
    face_thicknesses: &[(FaceHandle, f64)],
    options: &ShellOptions,
    minting: Minting,
) -> Result<ShellResult, ShellError> {
    popkern_core::kept_report!({
        let mut provenance = ShellProvenance::default();
        let mut result = crate::shell_from(
            brep,
            thickness,
            direction,
            removed_faces,
            face_thicknesses,
            options,
            Some(&mut provenance),
        )?;
        assign_shell_names(&mut result.brep, minting, brep, &provenance);
        let pre = popkern_blend::naming::PreOperationSnapshot::capture(brep);
        popkern_blend::naming::assign_output_edge_vertex_names(
            &mut result.brep,
            minting,
            &pre,
            &Tolerance::default(),
        );
        Ok(result)
    })
}
