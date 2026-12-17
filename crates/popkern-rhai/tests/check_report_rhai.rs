//! A script reads what was checked: each feature's `checks` in
//! `m.report()`, and `m.check(profile)` over the served bodies (FD2 S4).

use popkern_rhai::ScriptHost;
use rhai::{Array, Map};

const SCRIPT: &str = r#"let m = model();
let a = m.profile(xy()).rect(10.0, 10.0).at(5.0, 5.0).sketch("a").extrude(blind(10.0));
m.replay();
let r = m.report();
#{ feature: r.features[0].checks, full: m.check("full"), bad: m.check("thorough") }"#;

#[test]
fn a_script_reads_each_features_checks_and_a_full_check() {
    let host = ScriptHost::new();
    let out: Result<Map, _> = host.engine().eval::<Map>(SCRIPT);
    // An unknown profile is an error naming the profiles.
    let err = out.expect_err("unknown profile").to_string();
    assert!(err.contains("fast, structural, serving, full"), "{err}");
    let script = SCRIPT.replace(", bad: m.check(\"thorough\")", "");
    let out = host
        .engine()
        .eval::<Map>(&script)
        .unwrap_or_else(|e| panic!("{e}"));
    let feature = out["feature"].clone().cast::<Array>();
    assert_eq!(feature.len(), 1, "one body served");
    let row = feature[0].clone().cast::<Map>();
    assert_eq!(
        row["profile"].clone().into_string().unwrap_or_default(),
        "Serving"
    );
    assert!(row["clean_where_measured"].as_bool().unwrap_or(false));
    let full = out["full"].clone().cast::<Array>();
    let body = full[0].clone().cast::<Map>();
    assert_eq!(
        body["profile"].clone().into_string().unwrap_or_default(),
        "Full"
    );
    assert!(body["failed"].clone().cast::<Array>().is_empty());
    assert!(
        body["skipped"].clone().cast::<Array>().len() >= 14,
        "healing checks lie outside Full"
    );
}
