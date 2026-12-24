// Structural lint marker: this file is test code, included via #[path] under #[cfg(test)].

use super::*;

#[test]
fn a_new_entity_has_an_origin_until_it_goes() {
    let mut faces: EntityTable<FaceHandle, u32> = EntityTable::default();
    let f = faces.insert(1);
    assert_eq!(faces.origin(f), Some(&Origin::Unstated));
    faces.set_origin(f, Origin::New);
    let mut tried = faces.clone();
    assert_eq!(tried.remove(f), Some(1));
    assert_eq!(tried.origin(f), None);
    assert_eq!(faces.origin(f), Some(&Origin::New), "a clone's own");
    tried.set_origin(f, Origin::New);
    assert_eq!(tried.origin(f), None, "nothing is said of a stale handle");
    faces.retain(|_, _| false);
    assert_eq!(faces.origin(f), None);
    let mut fins: EntityTable<HalfEdgeHandle, u32> = EntityTable::default();
    let h = fins.insert(1);
    assert_eq!(fins.origin(h), None, "fins keep no history");
}

#[test]
fn a_table_is_stored_as_the_plain_map_it_was() {
    let mut map: SlotMap<VertexHandle, u32> = SlotMap::with_key();
    map.insert(7);
    let plain = serde_json::to_string(&map).expect("map");
    let table = EntityTable::from(map);
    assert_eq!(serde_json::to_string(&table).expect("table"), plain);
}
