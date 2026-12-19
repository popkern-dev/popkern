//! `.pkn` load-migration gate (design row 1h, E4; PK-629 version 5;
//! PK-1423 version 6): documents written by the version-3 and version-4
//! writers load under the current reader, their raw lengths read as
//! millimetres and brought into metres (the report says so), replay to
//! the body the same recipe builds today scaled by 1e-3, and re-save at
//! the current version; an assembly document is refused as one tree
//! with a typed error.

mod support;

use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_history::document_migration::LengthMigration;
use popkern_history::unit::Unit;
use popkern_history::{
    CURRENT_VERSION, FeatureTree, HistoryError, MIN_SUPPORTED_VERSION, ReplayOutcome, ReplayResult,
};

/// What a raw document's lengths are multiplied by on load.
const RAW: f64 = 1e-3;

/// `a` is `b` scaled by `k`, vertex for vertex, to rounding (matched
/// by place: a scaled body's last digits can reorder a sorted list).
fn scaled_vertices_match(a: &[[f64; 3]], b: &[[f64; 3]], k: f64) -> bool {
    let near = |p: &[f64; 3], q: &[f64; 3]| {
        p.iter()
            .zip(q)
            .all(|(x, y)| (x - y * k).abs() <= 1e-12 * k.max(y.abs() * k))
    };
    a.len() == b.len() && a.iter().all(|p| b.iter().any(|q| near(p, q)))
}

/// Frozen bytes from the version-3 writer (see `support::author_reference_document`).
const VERSION_3_DOCUMENT: &[u8] = include_bytes!("fixtures/reference-document-v3.pkn");

/// Frozen bytes from the version-4 writer: the same builder saved at
/// commit 4bb55614, before the version-5 envelope (PK-629).
const VERSION_4_DOCUMENT: &[u8] = include_bytes!("fixtures/reference-document-v4.pkn");

fn sorted_vertices(brep: &BRep) -> Vec<[f64; 3]> {
    let mut pts: Vec<[f64; 3]> = brep
        .vertices
        .values()
        .map(|v| [v.position.x, v.position.y, v.position.z])
        .collect();
    pts.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    pts
}

fn outcomes(tree: &FeatureTree, result: &ReplayResult) -> Vec<(String, String)> {
    tree.feature_labels()
        .into_iter()
        .map(|(label, id)| {
            let outcome = match &result.report.feature(id).expect("report").outcome {
                ReplayOutcome::Served => "served".to_string(),
                ReplayOutcome::Failed { error } => format!("failed: {error}"),
                ReplayOutcome::Suppressed { reason } => format!("suppressed: {reason:?}"),
            };
            (label, outcome)
        })
        .collect()
}

#[test]
fn fixture_is_a_version_3_document() {
    let text = String::from_utf8_lossy(VERSION_3_DOCUMENT);
    assert!(text.starts_with("{\"version\":3,"), "fixture must stay v3");
    assert!(
        !text.contains("naming_scheme"),
        "v3 had no naming-scheme field"
    );
    assert!(!text.contains("\"labels\""), "v3 had no label table");
    assert!(
        !text.contains("build_tolerance"),
        "v3 had no tolerance attribute"
    );
    assert_eq!(MIN_SUPPORTED_VERSION, 3);
    assert_eq!(CURRENT_VERSION, 6);
}

#[test]
fn version_3_document_loads_and_replays_clean_under_the_current_reader() {
    let mut loaded = FeatureTree::load(VERSION_3_DOCUMENT).expect("v3 loads");

    // Defaults for every field added since version 3; the raw lengths
    // are millimetres now, and the report says how they were moved.
    assert_eq!(loaded.build_tolerance(), None);
    assert_eq!(loaded.length_unit(), Some(Unit::Millimeters));
    assert_eq!(
        loaded.last_report().length_migration,
        Some(LengthMigration {
            from_version: 3,
            length_scale: RAW,
        })
    );
    assert!(loaded.labels().entities.is_empty());
    let labels: Vec<String> = loaded
        .feature_labels()
        .into_iter()
        .map(|(l, _)| l)
        .collect();
    assert_eq!(
        labels,
        ["Base Sketch", "Block", "Vertical Rounds", "Top Break"]
    );

    let result = loaded.replay(Tolerance::default()).expect("replay");
    assert_eq!(
        result.report.length_migration,
        loaded.last_report().length_migration
    );
    assert!(
        result.report.failures().next().is_none() && result.report.fallbacks().next().is_none(),
        "{:?}",
        result.report
    );
    let body = loaded.current_brep().expect("body").clone();
    body.validate().expect("replayed v3 document validates");
    assert_eq!(body.faces.len(), 10, "block + four G2 rounds");

    // The body the recipe builds today, a thousand times smaller.
    let mut fresh = support::author_reference_document();
    let fresh_result = fresh.replay(Tolerance::default()).expect("replay");
    let fresh_body = fresh.current_brep().expect("body");
    assert!(scaled_vertices_match(
        &sorted_vertices(&body),
        &sorted_vertices(fresh_body),
        RAW
    ));
    assert_eq!(body.edges.len(), fresh_body.edges.len());
    assert_eq!(outcomes(&loaded, &result), outcomes(&fresh, &fresh_result));
    assert!(
        outcomes(&loaded, &result)
            .iter()
            .any(|(l, o)| l == "Top Break" && o.starts_with("suppressed")),
        "suppression state survives migration"
    );
    let active = loaded.active_config();
    assert_eq!(
        active.map(|c| loaded.config(c).map(|c| c.name.clone())),
        None
    );
    assert_eq!(
        loaded.configs().len(),
        1,
        "the `tall` configuration survives"
    );
}

#[test]
fn migrated_document_resaves_at_the_current_version_and_round_trips() {
    let mut loaded = FeatureTree::load(VERSION_3_DOCUMENT).expect("v3 loads");
    loaded.replay(Tolerance::default()).expect("replay");
    let body = loaded.current_brep().expect("body").clone();

    let bytes = loaded.save().expect("save");
    let text = String::from_utf8_lossy(&bytes);
    assert!(text.starts_with("{\"version\":6,"), "{}", &text[..40]);
    assert!(text.contains("\"naming_scheme\":1"));

    // A version-6 document holds metres: it opens as saved.
    let mut again = FeatureTree::load(&bytes).expect("v6 loads");
    assert_eq!(again.last_report().length_migration, None);
    assert_eq!(again.length_unit(), Some(Unit::Millimeters));
    again.replay(Tolerance::default()).expect("replay");
    let again_body = again.current_brep().expect("body");
    assert_eq!(sorted_vertices(again_body), sorted_vertices(&body));
    assert_eq!(again.feature_labels(), loaded.feature_labels());
}

#[test]
fn versions_outside_the_supported_range_are_refused() {
    let text = String::from_utf8_lossy(VERSION_3_DOCUMENT);
    for (version, bumped) in [
        (2, text.replacen("\"version\":3", "\"version\":2", 1)),
        (7, text.replacen("\"version\":3", "\"version\":7", 1)),
    ] {
        match FeatureTree::load(bumped.as_bytes()) {
            Err(HistoryError::UnsupportedVersion {
                file_version,
                min_supported,
                max_supported,
            }) => {
                assert_eq!(
                    (file_version, min_supported, max_supported),
                    (version, 3, 6)
                );
            }
            other => panic!("version {version}: expected UnsupportedVersion, got {other:?}"),
        }
    }
}

#[test]
fn version_4_document_loads_and_replays_to_the_same_body() {
    let text = String::from_utf8_lossy(VERSION_4_DOCUMENT);
    assert!(text.starts_with("{\"version\":4,"), "fixture must stay v4");
    assert!(
        !text.contains("\"assembly\""),
        "v4 had no assembly envelope"
    );
    let mut loaded = FeatureTree::load(VERSION_4_DOCUMENT).expect("v4 loads");
    let result = loaded.replay(Tolerance::default()).expect("replay");
    let body = loaded.current_brep().expect("body").clone();
    let mut fresh = support::author_reference_document();
    let fresh_result = fresh.replay(Tolerance::default()).expect("replay");
    assert!(scaled_vertices_match(
        &sorted_vertices(&body),
        &sorted_vertices(fresh.current_brep().expect("body")),
        RAW
    ));
    assert_eq!(outcomes(&loaded, &result), outcomes(&fresh, &fresh_result));
    let resaved = loaded.save().expect("save");
    assert!(String::from_utf8_lossy(&resaved).starts_with("{\"version\":6,"));
}

#[test]
fn an_assembly_document_is_refused_as_one_tree() {
    let assembly =
        br#"{"version":5,"naming_scheme":1,"assembly":{"name":"a","definitions":[],"root":[]}}"#;
    match FeatureTree::load(assembly) {
        Err(HistoryError::AssemblyDocument) => {}
        other => panic!("expected AssemblyDocument, got {other:?}"),
    }
    // A version-4 reader saw neither key it knows: still a typed
    // refusal, by version, for the same bytes.
    let neither = br#"{"version":5,"naming_scheme":1}"#;
    assert!(matches!(
        FeatureTree::load(neither),
        Err(HistoryError::SerializeError(_))
    ));
}

/// A version-5 document authored in a true-SI unit (its build tolerance
/// scaled to the unit, here millimetres at 1e-9) already holds metres:
/// it opens unscaled, only dropping its tolerance for the kernel's.
#[test]
fn a_version_5_document_in_si_lengths_opens_unscaled() {
    let mut fresh = support::author_reference_document();
    fresh.set_build_tolerance(Some(Tolerance::default().with_linear(1e-9)));
    let bytes = fresh.save().expect("save");
    let text = String::from_utf8_lossy(&bytes).replacen("\"version\":6", "\"version\":5", 1);
    let mut loaded = FeatureTree::load(text.as_bytes()).expect("v5 loads");
    assert_eq!(loaded.last_report().length_migration, None);
    assert_eq!(loaded.build_tolerance(), None);
    loaded.replay(Tolerance::default()).expect("replay");
    fresh.set_build_tolerance(None);
    fresh.replay(Tolerance::default()).expect("replay");
    assert!(scaled_vertices_match(
        &sorted_vertices(loaded.current_brep().expect("body")),
        &sorted_vertices(fresh.current_brep().expect("body")),
        1.0
    ));
}
