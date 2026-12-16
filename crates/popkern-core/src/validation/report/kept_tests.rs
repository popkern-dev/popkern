//! The kept report and its content digest: a report lasts while the
//! content does, whatever writes it; names are not content.

use super::*;
use crate::geometry::Point3;
use crate::tolerance::Tolerance;
use crate::topology::BRep;
use crate::validation::report::CheckProfile;

fn cube() -> BRep {
    BRep::unit_cube(Tolerance::default()).unwrap_or_else(|e| panic!("cube: {e:?}"))
}

/// One way of changing a body's content.
type Edit = fn(&mut BRep);

#[test]
fn a_kept_report_lasts_while_the_content_does() {
    let request = CheckRequest::new(CheckProfile::Full);
    let edits: Vec<(&str, Edit)> = vec![
        ("journal setter", |b| {
            let v = b.vertices.keys().next().unwrap_or_default();
            let p = b.vertices[v].position;
            b.set_vertex_position(v, Point3::new(p.x + 1e-3, p.y, p.z));
        }),
        ("raw relink", |b| {
            let h = b.half_edges.keys().next().unwrap_or_default();
            let next = b.half_edges[h].next;
            b.half_edges[h].prev = next;
        }),
        ("tolerance stamp", |b| {
            if let Some(e) = b.edges.values_mut().next() {
                e.tolerance = Some(2e-6);
            }
        }),
        ("orientation flag", |b| {
            if let Some(s) = b.faces.values_mut().next().and_then(|f| f.surface.as_mut()) {
                s.orientation = !s.orientation;
            }
        }),
        ("body tolerance", |b| b.max_imprecision *= 2.0),
        ("euler operator", |b| {
            let h = b.half_edges.keys().next().unwrap_or_default();
            let _ = b.mev(h, Point3::new(0.5, 0.5, 2.0));
        }),
    ];
    for (name, edit) in edits {
        let mut b = cube();
        b.check_and_keep(&request);
        assert!(b.check_report().is_some(), "{name}: kept");
        let copy = b.clone();
        assert!(copy.check_report().is_some(), "{name}: a clone keeps it");
        edit(&mut b);
        assert!(b.check_report().is_none(), "{name}: stale after the edit");
    }
}

#[test]
fn names_do_not_age_a_report_and_a_stored_body_has_none() {
    let mut b = cube();
    b.check_and_keep(&CheckRequest::new(CheckProfile::Fast));
    if let Some(f) = b.faces.values_mut().next() {
        f.name = None;
    }
    b.name_pool = crate::naming::NamePool::new();
    assert!(b.check_report().is_some(), "names are not checked content");
    let stored = serde_json::to_string(&b).unwrap_or_default();
    let loaded: BRep = serde_json::from_str(&stored).unwrap_or_else(|e| panic!("load: {e}"));
    assert!(
        loaded.check_report().is_none(),
        "a loaded body is not checked"
    );
}

#[test]
fn checked_reuses_a_covering_report_and_replaces_a_narrower_one() {
    let mut b = cube();
    b.check_and_keep(&CheckRequest::new(CheckProfile::Full));
    let full_digest = b.content_digest();
    assert_eq!(
        b.checked(&CheckRequest::new(CheckProfile::Serving))
            .profile(),
        CheckProfile::Full
    );
    let mut c = cube();
    c.check_and_keep(&CheckRequest::new(CheckProfile::Structural));
    assert_eq!(
        c.checked(&CheckRequest::new(CheckProfile::Serving))
            .profile(),
        CheckProfile::Serving,
        "a structural report lacks check 9: it does not stand in for serving"
    );
    assert_eq!(b.content_digest(), full_digest, "checking changes nothing");
}

#[test]
fn the_digest_sees_one_ulp_and_nothing_but_content() {
    let b = cube();
    let mut moved = b.clone();
    let v = moved.vertices.keys().next().unwrap_or_default();
    let p = moved.vertices[v].position;
    moved.set_vertex_position(v, Point3::new(f64::from_bits(p.x.to_bits() + 1), p.y, p.z));
    assert_ne!(
        b.content_digest(),
        moved.content_digest(),
        "one ulp of one coordinate"
    );
    assert_eq!(
        b.content_digest(),
        b.clone().content_digest(),
        "a clone is the same content"
    );
    let rebuilt = cube();
    assert_eq!(
        b.content_digest(),
        rebuilt.content_digest(),
        "the same construction, the same digest"
    );
}
