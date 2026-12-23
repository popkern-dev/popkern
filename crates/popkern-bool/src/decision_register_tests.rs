//! The catalogue against the registers: every site has a golden case,
//! and every site the decision registry or the undecided register names
//! has the kind the register says (`decision_registry.txt` `rungs` are
//! fallbacks, `declines` declines; `undecided_register.txt`
//! `recorded_as` names undecided outcomes).

use std::collections::{BTreeMap, BTreeSet};

use popkern_core::decision::{DecisionDetail, DecisionKind};

const SITES: &str = include_str!("decision_detail.rs");
const REGISTRY: &str = include_str!("../../../tools/structural-tests/decision_registry.txt");
const UNDECIDED: &str = include_str!("../../../tools/structural-tests/undecided_register.txt");

/// The string literals of the `fn site` match in `source`.
fn site_literals(source: &str) -> BTreeSet<String> {
    let start = source.find("fn site(&self)").expect("fn site");
    let body = &source[start..];
    let end = body.find("\n    }\n").expect("end of fn site");
    body[..end]
        .split('"')
        .skip(1)
        .step_by(2)
        .map(str::to_string)
        .collect()
}

/// The names a register lists under `key` (one line, `;` or space
/// separated, `none` empty).
fn registered(text: &str, key: &str) -> Vec<String> {
    text.lines()
        .filter_map(|l| l.strip_prefix(&format!("{key}:")))
        .flat_map(|v| v.split([';', ' ']).map(str::trim).map(str::to_string))
        .filter(|n| !n.is_empty() && n != "none")
        .collect()
}

/// Whether a kind is the one a register's key says.
type KindTest = fn(DecisionKind) -> bool;

fn kinds() -> BTreeMap<&'static str, DecisionKind> {
    super::tests::every_site()
        .iter()
        .map(|r| (r.site(), r.kind()))
        .collect()
}

#[test]
fn every_site_has_a_golden_case() {
    let cased: BTreeSet<String> = kinds().keys().map(|s| s.to_string()).collect();
    assert_eq!(cased, site_literals(SITES));
}

#[test]
fn registered_sites_have_their_registered_kinds() {
    let kinds = kinds();
    let checks: [(&str, &str, KindTest); 3] = [
        (REGISTRY, "rungs", |k| {
            matches!(k, DecisionKind::FellBack { .. })
        }),
        (REGISTRY, "declines", |k| k == DecisionKind::Declined),
        (UNDECIDED, "recorded_as", |k| k == DecisionKind::Undecided),
    ];
    for (text, key, holds) in checks {
        for name in registered(text, key) {
            if let Some(kind) = kinds.get(name.as_str()) {
                assert!(holds(*kind), "{key} {name} is {kind:?}");
            }
        }
    }
}

/// The negative control: a register naming a fallback site as undecided
/// fails the kind check.
#[test]
fn a_site_registered_with_the_wrong_kind_is_caught() {
    let kinds = kinds();
    let planted = "recorded_as: PrimaryFallback\n";
    let wrong: Vec<String> = registered(planted, "recorded_as")
        .into_iter()
        .filter(|n| {
            kinds
                .get(n.as_str())
                .is_some_and(|k| *k != DecisionKind::Undecided)
        })
        .collect();
    assert_eq!(wrong, vec!["PrimaryFallback".to_string()]);
}
