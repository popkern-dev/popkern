//! The tables a body keeps its entities in: read by everyone, written
//! only through core, which keeps where each entity came from.
//!
//! A table reads exactly as the slot map it holds (it dereferences to
//! one), and gives no mutable access outside this crate, so code that
//! writes an entity directly does not compile: other crates go through
//! the body's own functions (`entity_writes`, the edit journal's
//! setters, the Euler operators). A new face is unstated and a new edge
//! or vertex lies between its neighbours until an operation says where it
//! came from, and a removed entity takes its origin with it
//! (`entity_history`): the table does both, so no caller can forget.
//!
//! Tests may write directly, to build a damaged body on purpose: the
//! `negative-controls` feature (each crate's dev-dependencies) gives
//! them the slot map mutably. A library build never enables it, so
//! `cargo check` without test targets is what holds library code to the
//! rule (`tools/quality-check.sh`).

use std::ops::Deref;
use std::sync::Arc;

use serde::{Deserialize, Deserializer, Serialize, Serializer};
use slotmap::{Key, SecondaryMap, SlotMap};

use super::entity_history::{Origin, Source};
use super::{
    EdgeHandle, FaceHandle, HalfEdgeHandle, LoopHandle, RegionHandle, ShellHandle, VertexHandle,
};

/// A table's handle type: what an entity of the table is taken to come
/// from until an operation says.
pub trait EntityKey: Key {
    /// The origin of a newly created entity; `None` for a kind whose
    /// history is not kept (fins, loops, shells, regions).
    const CREATED: Option<Origin>;
}

impl EntityKey for FaceHandle {
    const CREATED: Option<Origin> = Some(Origin::Unstated);
}
impl EntityKey for EdgeHandle {
    const CREATED: Option<Origin> = Some(Origin::Between);
}
impl EntityKey for VertexHandle {
    const CREATED: Option<Origin> = Some(Origin::Between);
}
impl EntityKey for HalfEdgeHandle {
    const CREATED: Option<Origin> = None;
}
impl EntityKey for LoopHandle {
    const CREATED: Option<Origin> = None;
}
impl EntityKey for ShellHandle {
    const CREATED: Option<Origin> = None;
}
impl EntityKey for RegionHandle {
    const CREATED: Option<Origin> = None;
}

/// An [`Origin`] as a table holds it. Nearly every entity is a piece of
/// one other, which takes no memory of its own; a longer list is shared by
/// the copies of the table (a blend clones its body often).
#[derive(Debug, Clone)]
pub(crate) enum Said {
    /// A piece of this one entity.
    PieceOf(Source),
    /// Any other naming its sources.
    Listed(Arc<Origin>),
    Between,
    New,
    Unstated,
}

impl Said {
    /// What was said.
    pub(crate) fn origin(&self) -> Origin {
        match self {
            Self::PieceOf(source) => Origin::Piece(vec![*source]),
            Self::Listed(origin) => Origin::clone(origin),
            Self::Between => Origin::Between,
            Self::New => Origin::New,
            Self::Unstated => Origin::Unstated,
        }
    }
}

impl From<Origin> for Said {
    fn from(origin: Origin) -> Self {
        match origin {
            Origin::Piece(of) => match of[..] {
                [source] => Self::PieceOf(source),
                _ => Self::Listed(Arc::new(Origin::Piece(of))),
            },
            Origin::From(_) => Self::Listed(Arc::new(origin)),
            Origin::Between => Self::Between,
            Origin::New => Self::New,
            Origin::Unstated => Self::Unstated,
        }
    }
}

/// One kind of entity of a body (see the module docs).
#[derive(Debug, Clone)]
pub struct EntityTable<K: EntityKey, V> {
    map: SlotMap<K, V>,
    /// Where the entities that are not simply the body's own came from
    /// (`entity_history`); shared by a clone until one of them writes it.
    origins: Arc<SecondaryMap<K, Said>>,
}

impl<K: EntityKey, V> Default for EntityTable<K, V> {
    fn default() -> Self {
        Self::from(SlotMap::with_key())
    }
}

impl<K: EntityKey, V> From<SlotMap<K, V>> for EntityTable<K, V> {
    fn from(map: SlotMap<K, V>) -> Self {
        Self {
            map,
            origins: Arc::default(),
        }
    }
}

impl<K: EntityKey, V> Deref for EntityTable<K, V> {
    type Target = SlotMap<K, V>;

    fn deref(&self) -> &Self::Target {
        &self.map
    }
}

/// Direct writes, for tests that damage a body on purpose.
#[cfg(any(test, feature = "negative-controls"))]
impl<K: EntityKey, V> std::ops::DerefMut for EntityTable<K, V> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.map
    }
}

impl<'a, K: EntityKey, V> IntoIterator for &'a EntityTable<K, V> {
    type Item = (K, &'a V);
    type IntoIter = slotmap::basic::Iter<'a, K, V>;

    fn into_iter(self) -> Self::IntoIter {
        self.map.iter()
    }
}

/// Direct writes, for tests that damage a body on purpose.
#[cfg(any(test, feature = "negative-controls"))]
impl<'a, K: EntityKey, V> IntoIterator for &'a mut EntityTable<K, V> {
    type Item = (K, &'a mut V);
    type IntoIter = slotmap::basic::IterMut<'a, K, V>;

    fn into_iter(self) -> Self::IntoIter {
        self.map.iter_mut()
    }
}

impl<K: EntityKey + Serialize, V: Serialize> Serialize for EntityTable<K, V> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.map.serialize(serializer)
    }
}

impl<'de, K: EntityKey, V> Deserialize<'de> for EntityTable<K, V>
where
    SlotMap<K, V>: Deserialize<'de>,
{
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        SlotMap::deserialize(deserializer).map(Self::from)
    }
}

impl<K: EntityKey, V> EntityTable<K, V> {
    /// Add an entity.
    pub(crate) fn insert(&mut self, value: V) -> K {
        self.insert_with_key(|_| value)
    }

    /// Add an entity that knows its own handle.
    pub(crate) fn insert_with_key(&mut self, make: impl FnOnce(K) -> V) -> K {
        let key = self.map.insert_with_key(make);
        if let Some(created) = K::CREATED {
            Arc::make_mut(&mut self.origins).insert(key, created.into());
        }
        key
    }

    /// Remove an entity; `None` for a stale handle.
    pub(crate) fn remove(&mut self, key: K) -> Option<V> {
        let value = self.map.remove(key)?;
        if self.origins.contains_key(key) {
            Arc::make_mut(&mut self.origins).remove(key);
        }
        Some(value)
    }

    /// Keep the entities `keep` accepts.
    pub(crate) fn retain(&mut self, keep: impl FnMut(K, &mut V) -> bool) {
        self.map.retain(keep);
        if self.origins.keys().any(|k| !self.map.contains_key(k)) {
            let map = &self.map;
            Arc::make_mut(&mut self.origins).retain(|k, _| map.contains_key(k));
        }
    }

    /// An entity for writing; `None` for a stale handle.
    pub(crate) fn get_mut(&mut self, key: K) -> Option<&mut V> {
        self.map.get_mut(key)
    }

    /// An entity for writing, by a handle known to be live (a stale one
    /// panics, as indexing does).
    #[track_caller]
    pub(crate) fn at(&mut self, key: K) -> &mut V {
        &mut self.map[key]
    }

    /// Every entity with its handle, for writing.
    pub(crate) fn iter_mut(&mut self) -> slotmap::basic::IterMut<'_, K, V> {
        self.map.iter_mut()
    }

    /// Every entity, for writing.
    pub(crate) fn values_mut(&mut self) -> slotmap::basic::ValuesMut<'_, K, V> {
        self.map.values_mut()
    }

    /// Every origin said, shared.
    pub(crate) fn origins(&self) -> Arc<SecondaryMap<K, Said>> {
        Arc::clone(&self.origins)
    }

    /// What was said of where `key` came from; `None` for the body's own.
    pub(crate) fn origin(&self, key: K) -> Option<Origin> {
        self.origins.get(key).map(Said::origin)
    }

    /// Say where `key` came from (ignored for a stale handle).
    pub(crate) fn set_origin(&mut self, key: K, origin: impl Into<Said>) {
        if self.map.contains_key(key) {
            Arc::make_mut(&mut self.origins).insert(key, origin.into());
        }
    }

    /// Take every entity as the table's own from here on.
    pub(crate) fn forget_origins(&mut self) {
        if !self.origins.is_empty() {
            self.origins = Arc::default();
        }
    }
}

#[cfg(test)]
#[path = "entity_table_tests.rs"]
mod tests;
