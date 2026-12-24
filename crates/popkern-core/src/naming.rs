//! Stable topological naming — types and pool.
//!
//! Names are persistent identifiers for topological entities (vertices, edges,
//! faces) that survive feature-tree re-execution. A [`NameId`] is a lightweight
//! index into a [`NamePool`]. Each pool entry stores the [`EntityName`] (the
//! recipe that produced the entity) and an optional [`GeometricCriteria`] hint
//! (used by the resolver when structural names collide).

use popkern_math::hash::FastHashMap as HashMap;
use popkern_math::hash::FastHashSet as HashSet;
use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::naming_criteria::GeometricCriteria;
use crate::naming_store::ChunkedVec;

/// Version of the entity-naming scheme this kernel mints: the rule set
/// that decides which [`EntityName`] (operation, role category, index,
/// ancestors) each face, edge, and vertex receives from each operation.
///
/// Documents record the scheme they were written under next to their
/// format version. Changing how any operation mints names — role
/// categories, index order, ancestor recording — is a scheme change:
/// bump this constant and keep the previous scheme's rules reachable
/// (or ship a document migration), because every stored reference is
/// an [`EntityName`] minted under the old rules.
///
/// - **1**: the original rules.
/// - **2** (PK-677): a boolean imports each operand's names into the
///   result pool by value ([`NamePool::import`]), so a tool-side name's
///   ancestor ids are the result pool's. Scheme 1 interned them as-is,
///   leaving ancestor ids that pointed into the tool's pool. A tree
///   keeps the scheme it was recorded under and replays with its rules.
/// - **3** (PK-731): a boolean's result pool starts as the target
///   operand's pool, so the target's names keep their ids (scheme 2
///   rebuilt the result pool by importing every operand name, which
///   renumbered them and cost the whole history per boolean).
/// - **4** (PK-803): a boolean's CARRIED entities — the target's
///   faces, edges and vertices it leaves unchanged and clear of the
///   tool — keep the target's names and lineage instead of minting a
///   `Modified` name and re-flattening their ancestry each operation.
/// - **5** (PK-1121): a boolean's other entities are named by what they
///   are pieces of, never by position: a face by the operand faces it
///   is a piece of, an edge by the operand edges it is a piece of and
///   its faces' names, a vertex by the operand vertex it lies on and its
///   edges' names, entities sharing those ranked by their neighbours.
///   Scheme 4 matched by centroid or midpoint within a hundred
///   tolerances and numbered the rest in slot order, so a tool moved
///   upstream renumbered the faces and edges it cut.
/// - **6** (PK-1160): a contact that survives with no edges (a vertex
///   loop of a face, where a general body's pieces touch at a point) is
///   [`RoleCategory::Contact`], named by the faces it lies on; scheme 5
///   named it a `Junction` of no edges, or (a general boolean's result
///   named before its pieces were glued) left it unnamed. A general
///   two-operand boolean names its result after the glue, as the
///   partition's operations do, so the entities the glue makes (a
///   contact vertex, the pieces of an edge split there, a contact
///   curve imprinted on a face) are named with the rest.
/// - **7** (tangency design §4.8, W3.7): an edge where pieces touch
///   along a curve (its ring holds more than two fins) with no edge of
///   its own to descend from, a tangent contact curve imprinted on both
///   faces, is [`RoleCategory::Contact`], named by the faces it lies on;
///   scheme 6 named it an `Intersection` of those faces.
/// - **8** (PK-1465): every feature's result is named. An operation that
///   leaves an entity unnamed (thicken, face deletion and offset, a solid
///   offset, fasteners, hinges) has its result named as a boolean's is,
///   by what each entity is a piece of on the feature's input; scheme 7
///   served those bodies with no names.
/// - **9** (PK-1426): a result is named from its history
///   ([`crate::naming_from_history`]), by one function whatever the
///   operation: what is still whole keeps its name, a piece is `Modified`,
///   what is made from an entity is `Generated` with it as ancestor.
///   Schemes to 8 matched the result's shape against the operands', each
///   operation its own way, and a blend or a shell renamed every entity.
pub const NAMING_SCHEME_VERSION: u32 = 9;

/// The first scheme that names results from their history.
const NAMES_FROM_HISTORY: u32 = 9;

/// The oldest naming scheme this kernel still replays.
pub const OLDEST_NAMING_SCHEME: u32 = 1;

/// Which operation a result is being named under, and by which scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Minting {
    /// The operation new names carry.
    pub operation: OperationId,
    /// The naming scheme: [`NAMING_SCHEME_VERSION`], or the one a stored
    /// document was made under.
    pub scheme: u32,
}

impl Minting {
    /// Naming under `operation` by the newest scheme.
    pub fn new(operation: OperationId) -> Self {
        Self {
            operation,
            scheme: NAMING_SCHEME_VERSION,
        }
    }

    /// The same by naming scheme `scheme`.
    #[must_use]
    pub fn by_scheme(self, scheme: u32) -> Self {
        Self { scheme, ..self }
    }

    /// Itself where the scheme is one that matches a result's shape
    /// against the operands' (each operation's own rules, kept for the
    /// documents stored under them), `None` where names come from the
    /// history.
    pub fn by_matching(self) -> Option<Self> {
        (self.scheme < NAMES_FROM_HISTORY).then_some(self)
    }
}

// ---------------------------------------------------------------------------
// Primitive handles
// ---------------------------------------------------------------------------

/// Lightweight opaque handle to a name stored in a [`NamePool`].
///
/// Indexes into `NamePool::names`. Ids are stable within a single pool but
/// must be remapped when pools are merged or compacted.
#[derive(Debug, Clone, Copy, Hash, Eq, PartialEq, Serialize, Deserialize)]
pub struct NameId(pub u32);

/// Identifier for a modelling operation (e.g. a fillet, a boolean, an extrude).
///
/// Assigned by the feature tree; two executions of the same feature use the
/// same `OperationId`.
#[derive(Debug, Clone, Copy, Hash, Eq, PartialEq, Default, Serialize, Deserialize)]
pub struct OperationId(pub u64);

// ---------------------------------------------------------------------------
// Role
// ---------------------------------------------------------------------------

/// Broad category describing how an entity was produced by an operation.
#[derive(Debug, Clone, Copy, Hash, Eq, PartialEq, Serialize, Deserialize)]
pub enum RoleCategory {
    /// An existing entity that was modified in place (e.g. a face that was split).
    Modified,
    /// An entity generated by the operation itself (e.g. the lateral face of an extrude).
    Generated,
    /// A lateral (side) entity, e.g. the cylindrical face of a fillet.
    Lateral,
    /// A cap entity, e.g. the flat end-caps of an extrude.
    Cap,
    /// An entity produced at the intersection of two shapes.
    Intersection,
    /// An entity produced where three or more entities meet.
    Junction,
    /// Where pieces of a general body touch with no edge to meet at: a
    /// vertex loop of a face, named by the faces it lies on (scheme 6).
    Contact,
}

/// Role of an entity within a single operation.
///
/// `category` describes what kind of entity was produced; `index`
/// disambiguates when the same operation produces multiple entities
/// of the same category.
#[derive(Debug, Clone, Copy, Hash, Eq, PartialEq, Serialize, Deserialize)]
pub struct EntityRole {
    /// Broad category.
    pub category: RoleCategory,
    /// Zero-based index within that category for this operation.
    pub index: u32,
}

// ---------------------------------------------------------------------------
// EntityName
// ---------------------------------------------------------------------------

/// The full name of a topological entity.
///
/// Names are *recipes*: they describe how an entity was produced. Two
/// entities with the same name are considered the same entity across
/// re-executions of the feature tree.
///
/// **No `f64` fields** — floating-point values are stored in
/// [`GeometricCriteria`] separately, so that `Hash` and `Eq` are exact.
#[derive(Debug, Clone, Hash, Eq, PartialEq, Serialize, Deserialize)]
pub struct EntityName {
    /// The operation that produced this entity.
    pub operation: OperationId,
    /// The role of this entity within the operation.
    pub role: EntityRole,
    /// The names of ancestor entities that this entity derives from.
    ///
    /// For example, the intersection edge between face A and face B stores
    /// the names of A and B as ancestors.
    pub ancestors: Vec<NameId>,
}

// ---------------------------------------------------------------------------
// OperationLabels
// ---------------------------------------------------------------------------

/// Human-readable labels for operations, keyed by [`OperationId`].
///
/// Useful for debugging and for displaying the feature tree in a UI.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct OperationLabels {
    /// Map from operation id to a display label.
    pub labels: HashMap<OperationId, String>,
}

// ---------------------------------------------------------------------------
// NamePool
// ---------------------------------------------------------------------------

/// Central store for all [`EntityName`]s in a model.
///
/// Deduplicates names on insertion — interning the same name twice returns
/// the same [`NameId`]. The reverse index is rebuilt from the names when
/// needed (e.g. after deserialization).
///
/// Storage is copy-on-write in shared chunks (PK-731,
/// `naming_store`): a clone costs one pointer per chunk, not a copy of
/// every name, because a body's pool carries its whole history and
/// every BRep clone carries the pool.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NamePool {
    /// Names stored in insertion order. `NameId(i)` indexes this.
    names: ChunkedVec<EntityName>,
    /// Optional geometric criteria stored parallel to `names`: `None`
    /// when no geometric hint is available or relevant.
    criteria: ChunkedVec<Option<GeometricCriteria>>,
    /// Provenance beside each name (PK-633): the names (as VALUES, so
    /// they stay comparable across pools) of the entities this one was
    /// cut, trimmed or carried from, transitively. NOT part of a name's
    /// identity — a stable name never changes because lineage was
    /// recorded — but what lets a label or spelled name bound earlier
    /// find its entity after a later operation. Parallel to `names`
    /// (shorter in documents written before it existed: missing entries
    /// are empty). See [`NamePool::add_lineage`].
    #[serde(default)]
    pub(crate) lineage: ChunkedVec<crate::naming_lineage::LineageEntry>,
    /// Reverse index: name hash → the first id with that hash. Rebuilt
    /// after deserialization.
    #[serde(skip)]
    index: Arc<HashMap<u64, NameId>>,
    /// Ids whose name hash collides with an earlier, different name's.
    #[serde(skip)]
    collisions: Arc<HashMap<u64, Vec<NameId>>>,
}

impl Default for NamePool {
    fn default() -> Self {
        Self::new()
    }
}

/// The index key of a name (deterministic: SipHash with fixed keys).
fn name_hash(name: &EntityName) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut hasher = std::hash::DefaultHasher::new();
    name.hash(&mut hasher);
    hasher.finish()
}

impl NamePool {
    /// Create an empty pool.
    pub fn new() -> Self {
        Self {
            names: ChunkedVec::default(),
            criteria: ChunkedVec::default(),
            lineage: ChunkedVec::default(),
            index: Arc::new(HashMap::default()),
            collisions: Arc::new(HashMap::default()),
        }
    }

    /// Intern a name, returning the existing [`NameId`] if already present.
    ///
    /// `criteria` is stored alongside the name and replaces the existing
    /// criteria if the name was already in the pool.
    pub fn intern(&mut self, name: EntityName, criteria: Option<GeometricCriteria>) -> NameId {
        let hash = name_hash(&name);
        if let Some(id) = self.find_hashed(&name, hash) {
            // Update criteria even if the name is already present.
            if self.criteria.get(id.0 as usize) != Some(&criteria)
                && let Some(slot) = self.criteria.get_mut(id.0 as usize)
            {
                *slot = criteria;
            }
            return id;
        }
        let id = NameId(self.names.len() as u32);
        self.index_insert(hash, id);
        self.names.push(name);
        self.criteria.push(criteria);
        self.pad_lineage();
        id
    }

    /// Record `id` under `hash` in the reverse index.
    fn index_insert(&mut self, hash: u64, id: NameId) {
        if self.index.contains_key(&hash) {
            Arc::make_mut(&mut self.collisions)
                .entry(hash)
                .or_default()
                .push(id);
        } else {
            Arc::make_mut(&mut self.index).insert(hash, id);
        }
    }

    fn find_hashed(&self, name: &EntityName, hash: u64) -> Option<NameId> {
        let first = *self.index.get(&hash)?;
        if self.get(first) == Some(name) {
            return Some(first);
        }
        self.collisions
            .get(&hash)?
            .iter()
            .copied()
            .find(|id| self.get(*id) == Some(name))
    }

    /// Keep `lineage` as long as `names` (documents written before
    /// lineage existed carry a shorter list).
    fn pad_lineage(&mut self) {
        while self.lineage.len() < self.names.len() {
            self.lineage.push(Default::default());
        }
    }

    /// Look up a name by id.
    pub fn get(&self, id: NameId) -> Option<&EntityName> {
        self.names.get(id.0 as usize)
    }

    /// Look up the geometric criteria for a name id.
    pub fn get_criteria(&self, id: NameId) -> Option<&GeometricCriteria> {
        self.criteria.get(id.0 as usize)?.as_ref()
    }

    /// Every name with its id, in insertion order.
    pub fn names(&self) -> impl Iterator<Item = (NameId, &EntityName)> {
        self.names
            .iter()
            .enumerate()
            .map(|(i, name)| (NameId(i as u32), name))
    }

    /// Find the id for an existing name without inserting.
    pub fn find(&self, name: &EntityName) -> Option<NameId> {
        self.find_hashed(name, name_hash(name))
    }

    /// Rebuild the reverse index from the names.
    ///
    /// Call after deserialization (the index is not serialized).
    pub fn rebuild_index(&mut self) {
        let mut index = HashMap::default();
        let mut collisions: HashMap<u64, Vec<NameId>> = HashMap::default();
        for (i, name) in self.names.iter().enumerate() {
            let hash = name_hash(name);
            match index.entry(hash) {
                std::collections::hash_map::Entry::Occupied(_) => {
                    collisions.entry(hash).or_default().push(NameId(i as u32));
                }
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(NameId(i as u32));
                }
            }
        }
        self.index = Arc::new(index);
        self.collisions = Arc::new(collisions);
        self.pad_lineage();
    }

    /// Number of names in the pool.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// True if the pool is empty.
    pub fn is_empty(&self) -> bool {
        self.names.len() == 0
    }

    /// Whether this pool begins with every entry of `prefix` — names
    /// and lineage, at the same ids — so each of `prefix`'s names is
    /// already this pool's name of the same id with the same ancestry.
    /// Cheap for a pool grown from a clone of `prefix` (shared chunks
    /// compare by pointer).
    pub fn extends(&self, prefix: &NamePool) -> bool {
        self.keeps_names_of(prefix) && self.lineage.extends(&prefix.lineage)
    }

    /// Whether every name of `prefix` is this pool's name of the same
    /// id (lineage aside: a later operation may prune it).
    pub fn keeps_names_of(&self, prefix: &NamePool) -> bool {
        self.names.extends(&prefix.names)
    }

    /// Import all names from `other` into `self`.
    ///
    /// Returns a map from `other`'s [`NameId`]s to their new ids in `self`.
    /// Ancestor references inside imported names are also remapped so they
    /// point into `self`.
    ///
    /// Names that already exist in `self` are not duplicated; they receive
    /// the existing id in the returned map.
    pub fn merge(&mut self, other: &NamePool) -> HashMap<NameId, NameId> {
        let mut remap: HashMap<NameId, NameId> = HashMap::default();

        for (old_id, name) in other.names() {
            // Remap ancestors using what we've mapped so far.
            let new_ancestors: Vec<NameId> = name
                .ancestors
                .iter()
                .map(|a| remap.get(a).copied().unwrap_or(*a))
                .collect();
            let remapped = EntityName {
                operation: name.operation,
                role: name.role,
                ancestors: new_ancestors,
            };
            let criteria = other.criteria.get(old_id.0 as usize).cloned().flatten();
            let new_id = self.intern(remapped, criteria);
            self.add_lineage(new_id, other.lineage(old_id).iter().cloned());
            remap.insert(old_id, new_id);
        }
        remap
    }

    /// Remove unreferenced names and return a remapping of surviving ids.
    ///
    /// `referenced` is the set of ids that must be kept. Ancestors of
    /// referenced names are **not** automatically preserved — call sites
    /// should include transitive ancestors in `referenced` if needed.
    ///
    /// Returns a map from old [`NameId`] to new [`NameId`] for all surviving
    /// names. Dead names have no entry in the map.
    pub fn compact(&mut self, referenced: &HashSet<NameId>) -> HashMap<NameId, NameId> {
        let mut remap: HashMap<NameId, NameId> = HashMap::default();
        let mut new_names: Vec<EntityName> = Vec::new();
        let mut new_criteria: Vec<Option<GeometricCriteria>> = Vec::new();
        let mut new_lineage: Vec<crate::naming_lineage::LineageEntry> = Vec::new();

        for (old_id, name) in self.names() {
            if !referenced.contains(&old_id) {
                continue;
            }
            let i = old_id.0 as usize;
            remap.insert(old_id, NameId(new_names.len() as u32));
            new_names.push(name.clone());
            new_criteria.push(self.criteria.get(i).cloned().flatten());
            new_lineage.push(self.lineage.get(i).cloned().unwrap_or_default());
        }

        // Remap ancestor references inside surviving names.
        for name in &mut new_names {
            for ancestor in &mut name.ancestors {
                if let Some(&mapped) = remap.get(ancestor) {
                    *ancestor = mapped;
                }
            }
        }

        self.names = ChunkedVec::from_vec(new_names);
        self.criteria = ChunkedVec::from_vec(new_criteria);
        self.lineage = ChunkedVec::from_vec(new_lineage);
        self.rebuild_index();
        remap
    }
}

#[cfg(test)]
#[path = "naming_tests.rs"]
mod tests;
