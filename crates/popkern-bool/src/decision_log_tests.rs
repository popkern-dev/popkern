//! What a decision log renders and compares.

use super::sites_new_to_the_shadow_file;
use crate::decision::BoolDecision;
use popkern_core::decision::DecisionDetail as _;

/// Sites that wrote no shadow line before render a line beginning with
/// their site name.
#[test]
fn sites_new_to_the_shadow_file_lead_with_their_name() {
    for r in sites_new_to_the_shadow_file() {
        assert!(r.render().starts_with(r.site()), "{}", r.render());
    }
}

/// The contact discovery's solve time is a measurement of the run: two
/// runs that decided alike compare equal.
#[test]
fn a_solve_time_does_not_make_two_logs_differ() {
    let at = |ms: f64| {
        popkern_core::decision::record(|| {
            popkern_core::decision::emit(BoolDecision::ContactDiscovery {
                pairs: 4,
                searched: 3,
                contacts: 2,
                kept: 1,
                solve_ms: ms,
            })
        })
        .1
    };
    assert_eq!(at(1.0), at(250.0));
    assert_ne!(at(1.0).rendered(), at(250.0).rendered());
}
