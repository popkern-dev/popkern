//! Serde-backed conversions of reports, evidence, and parameter
//! listings into script values (maps and arrays). Floats cross
//! bit-exactly: `to_dynamic` places an `f64` directly into the value.

use popkern_script::ParamInfo;
use rhai::{Dynamic, Map};
use serde::Serialize;

use crate::args::unit_name;

/// Serialise any report-style record into a script map/array.
pub fn to_value<T: Serialize>(value: &T) -> Dynamic {
    rhai::serde::to_dynamic(value).unwrap_or(Dynamic::UNIT)
}

/// A replay report as a map with the derived `is_clean`, `failures`
/// and `downgraded_blends` views the spec §11 shape lists.
pub fn report_map(report: &popkern_history::replay_report::ReplayReport) -> Dynamic {
    let mut map = to_value(report).try_cast::<Map>().unwrap_or_default();
    map.insert("is_clean".into(), report.is_clean().into());
    map.insert(
        "failures".into(),
        Dynamic::from_array(report.failures().map(to_value).collect()),
    );
    map.insert(
        "downgraded_blends".into(),
        Dynamic::from_array(report.downgraded_blends().map(to_value).collect()),
    );
    // What was checked on each body a feature touched (not serialized:
    // added to each feature's map in order).
    if let Some(features) = map
        .get_mut("features")
        .and_then(|f| f.write_lock::<rhai::Array>())
    {
        let mut features = features;
        for (row, value) in report.features.iter().zip(features.iter_mut()) {
            if let Some(mut feature) = value.write_lock::<Map>() {
                feature.insert("checks".into(), checks_array(&row.checks));
            }
        }
    }
    Dynamic::from_map(map)
}

/// Each body's check report as `#{ body, profile, clean,
/// clean_where_measured, failed: [#{ check, defects }], skipped:
/// [#{ check, reason }], unmeasured }` (FD2 S4).
pub fn checks_array(
    checks: &[(
        popkern_history::BodyId,
        popkern_core::validation::CheckReport,
    )],
) -> Dynamic {
    use popkern_core::validation::CheckOutcome;
    Dynamic::from_array(
        checks
            .iter()
            .map(|(body, report)| {
                let mut m = Map::new();
                m.insert("body".into(), Dynamic::from(i64::from(body.0)));
                m.insert("profile".into(), format!("{:?}", report.profile()).into());
                m.insert("clean".into(), report.checked_clean().into());
                m.insert(
                    "clean_where_measured".into(),
                    report.clean_where_measured().into(),
                );
                let failed = report
                    .outcomes()
                    .iter()
                    .filter_map(|(check, outcome)| match outcome {
                        CheckOutcome::Failed { defects, .. } => {
                            let mut f = Map::new();
                            f.insert("check".into(), format!("{check:?}").into());
                            f.insert(
                                "defects".into(),
                                Dynamic::from_array(
                                    defects.iter().map(|d| d.to_string().into()).collect(),
                                ),
                            );
                            Some(Dynamic::from_map(f))
                        }
                        _ => None,
                    })
                    .collect();
                m.insert("failed".into(), Dynamic::from_array(failed));
                let skipped = report
                    .skipped()
                    .map(|(check, reason)| {
                        let mut s = Map::new();
                        s.insert("check".into(), format!("{check:?}").into());
                        s.insert("reason".into(), format!("{reason:?}").into());
                        Dynamic::from_map(s)
                    })
                    .collect();
                m.insert("skipped".into(), Dynamic::from_array(skipped));
                m.insert(
                    "unmeasured".into(),
                    Dynamic::from(report.unmeasured().count() as i64),
                );
                Dynamic::from_map(m)
            })
            .collect(),
    )
}

/// A parameter row as `#{ name, value, unit, expression, bounds, read_only }`.
pub fn param_map(info: &ParamInfo) -> Dynamic {
    let mut map = Map::new();
    map.insert("name".into(), info.name.clone().into());
    map.insert("value".into(), Dynamic::from(info.value));
    map.insert("unit".into(), unit_name(info.unit).into());
    map.insert(
        "expression".into(),
        match &info.expression {
            Some(text) => text.clone().into(),
            None => Dynamic::UNIT,
        },
    );
    map.insert(
        "bounds".into(),
        match info.bounds {
            Some((lo, hi)) => Dynamic::from_array(vec![Dynamic::from(lo), Dynamic::from(hi)]),
            None => Dynamic::UNIT,
        },
    );
    map.insert("read_only".into(), info.read_only.into());
    Dynamic::from_map(map)
}

/// `#{ label, name }` for an entity label row.
pub fn label_map(label: &str, name: &popkern_core::naming::EntityName) -> Dynamic {
    let mut map = Map::new();
    map.insert("label".into(), label.to_string().into());
    map.insert("name".into(), format!("{name:?}").into());
    Dynamic::from_map(map)
}
