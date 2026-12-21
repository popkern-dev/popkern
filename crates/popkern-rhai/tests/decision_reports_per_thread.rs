//! Two documents replayed at once on two threads each report only their
//! own decisions (`docs/architecture/decision-records.md` §8, §9).
//!
//! Before decision records the feature tree read popkern-bool's
//! sub-tolerance features from a list every thread of the process
//! shared, so a server replaying two sessions at once could put one
//! session's warning in the other's report. Here document A unites two
//! blocks across a gap under the linear tolerance (the union closes it:
//! a sub-tolerance warning on its row) while document B unites two
//! blocks a clear gap apart, both replaying at the same moment.

use std::sync::Barrier;

use popkern_rhai::ScriptHost;

/// Two blocks `gap` apart along x, united.
fn document(gap: f64) -> String {
    format!(
        r#"let m = model(#{{ unit: `m` }});
let a = m.profile(xy()).rect(10.0, 10.0).at(5.0, 5.0).sketch("a").extrude(blind(10.0));
let b = m.tool(|m| m.profile(xy()).rect(10.0, 10.0).at({x}, 5.0).sketch("b").extrude(blind(10.0)));
a = a.union(b);
m"#,
        x = 15.0 + gap
    )
}

/// What a document's report says: each warning's message, and the sites
/// its rows' decision logs hold.
struct Reported {
    warnings: Vec<String>,
    sites: Vec<&'static str>,
}

fn replay(gap: f64, start: &Barrier) -> Reported {
    let source = document(gap);
    start.wait();
    let mut host = ScriptHost::new();
    let mut outcome = host
        .run(&source, "blocks.rhai")
        .unwrap_or_else(|e| panic!("{}", e.render()));
    let model = outcome.model.as_mut().expect("model");
    let report = model.report();
    Reported {
        warnings: report.warnings().map(|(_, w)| w.message.clone()).collect(),
        sites: report
            .features
            .iter()
            .flat_map(|f| f.decisions.records().iter().map(|r| r.site))
            .collect(),
    }
}

#[test]
fn two_documents_replayed_at_once_report_only_their_own_decisions() {
    let start = Barrier::new(2);
    let (slot, apart) = std::thread::scope(|s| {
        // The documents are in metres: half the 1e-8 resolution closes,
        // a micron stays apart.
        let slot = s.spawn(|| replay(5e-9, &start));
        let apart = s.spawn(|| replay(1e-6, &start));
        (
            slot.join().expect("document A"),
            apart.join().expect("document B"),
        )
    });
    let closed: Vec<&String> = slot
        .warnings
        .iter()
        .filter(|m| m.contains("the union closed the gap"))
        .collect();
    assert_eq!(closed.len(), 1, "{:?}", slot.warnings);
    assert!(slot.sites.contains(&"SubTolerance"), "{:?}", slot.sites);
    assert!(
        !apart
            .warnings
            .iter()
            .any(|m| m.contains("under the linear tolerance")
                || m.contains("the union closed the gap")),
        "{:?}",
        apart.warnings
    );
    assert!(!apart.sites.contains(&"SubTolerance"), "{:?}", apart.sites);
}
