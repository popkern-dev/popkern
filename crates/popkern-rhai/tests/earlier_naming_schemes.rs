//! A stored document keeps the names it was saved with.
//!
//! The documents under `fixtures/naming_scheme_8` were saved by the build
//! before results were named from their history. Replayed under each
//! earlier naming scheme, every entity of every body must carry the name
//! that build gave it: `names.txt` holds a digest of those names per
//! document and scheme.

use std::fmt::Write;
use std::path::PathBuf;

use popkern_core::naming::NameId;
use popkern_core::topology::BRep;
use popkern_history::FeatureTree;

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/naming_scheme_8")
}

/// The names of `body` spelled out, with how much lineage each keeps, in
/// storage order.
fn spell(body: &BRep, out: &mut String) {
    let mut name = |kind: char, id: Option<NameId>| {
        let value = id.and_then(|id| body.name_pool.value_of(id));
        let value = serde_json::to_string(&value).expect("a name is JSON");
        let lineage = id.map_or(0, |id| body.name_pool.lineage(id).len());
        writeln!(out, "{kind} {value} {lineage}").expect("a string takes it");
    };
    body.faces.values().for_each(|f| name('f', f.name));
    body.edges.values().for_each(|e| name('e', e.name));
    body.vertices.values().for_each(|v| name('v', v.name));
}

/// FNV-1a, so the digests in `names.txt` depend on nothing but the names.
fn digest(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

#[test]
fn stored_documents_keep_their_names_under_every_earlier_scheme() {
    let dir = fixtures();
    let mut documents: Vec<PathBuf> = std::fs::read_dir(&dir)
        .expect("the fixtures")
        .map(|entry| entry.expect("an entry").path())
        .filter(|path| path.extension().is_some_and(|e| e == "pkn"))
        .collect();
    documents.sort();
    assert!(!documents.is_empty());

    let mut got = String::new();
    for path in &documents {
        let text = std::fs::read_to_string(path).expect("a document");
        let document = path.file_stem().and_then(|s| s.to_str()).expect("a name");
        for scheme in 1..=8 {
            let saved = "\"naming_scheme\":8";
            assert!(text.contains(saved), "{document}");
            let text = text.replace(saved, &format!("\"naming_scheme\":{scheme}"));
            let mut tree = FeatureTree::load(text.as_bytes()).expect("loads");
            tree.replay().expect("replays");
            let mut names = String::new();
            for body in tree.bodies().into_iter().filter_map(|b| tree.body_brep(b)) {
                spell(body, &mut names);
            }
            writeln!(got, "{document} {scheme} {:016x}", digest(&names)).expect("a string");
        }
    }
    let want = std::fs::read_to_string(dir.join("names.txt")).unwrap_or_default();
    assert_eq!(got, want, "the names each document replays to");
}
