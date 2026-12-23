use super::*;
use popkern_core::attempt::Rung;

/// Every request and the caps it is given, as one table.
#[test]
fn every_request_has_its_order() {
    use CornerConstruction::{Auto, Classic, Fitted, RollingBall, Setback};
    let mut table = String::new();
    for construction in [Auto, Setback, Fitted, Classic, RollingBall] {
        for strict in [false, true] {
            for continuity in [ContinuityLevel::G1, ContinuityLevel::G2] {
                for user_setback in [false, true] {
                    let orders = CornerOrders::of(CornerAsk {
                        cap: CornerCapPreference {
                            construction,
                            strict,
                        },
                        continuity,
                        user_setback,
                    });
                    let caps: Vec<_> = orders.caps.iter().map(|c| c.name()).collect();
                    table += &format!(
                        "{} {} {continuity:?} {}: {} | {} fits{}\n",
                        construction.spelling(),
                        if strict { "strict" } else { "-" },
                        if user_setback { "stations" } else { "-" },
                        caps.join(", "),
                        orders.fits.len(),
                        if orders.strict { " | or decline" } else { "" },
                    );
                }
            }
        }
    }
    assert_eq!(table, include_str!("corner_ladders_orders.txt"), "{table}");
}

/// The surfaces of a cut corner: five or more sides have no base patch.
#[test]
fn a_corner_of_five_sides_has_no_base_patch() {
    assert_eq!(SurfaceRung::order(4), &SurfaceRung::ALL);
    assert!(!SurfaceRung::order(5).contains(&SurfaceRung::BasePatch));
}

/// Each fitted cap is one mode on one border, and no two are the same.
#[test]
fn the_fits_are_distinct() {
    let all: Vec<_> = FitRung::ALL.map(FitRung::mode_and_border).to_vec();
    for (i, a) in all.iter().enumerate() {
        assert!(!all[..i].contains(a), "{a:?}");
    }
}

/// A spent budget settles the corner whatever reason its step gave; any
/// other reason leaves the next rung.
#[test]
fn a_spent_budget_settles_the_corner() {
    use crate::construct::corner_climb::close_attempt;
    use popkern_core::attempt::Climb;

    let mut budget = Budget::new(1);
    let mut climb = Climb::new(&CornerRung::ALL);
    climb.next_rung();
    assert!(budget.spend(CornerRung::LADDER).is_ok());
    close_attempt(&mut climb, &budget, "no cap fits");
    assert_eq!(climb.next_rung(), Some(CornerRung::SetbackCaps));
    assert!(budget.spend(CapRung::LADDER).is_err());
    close_attempt(&mut climb, &budget, "no cap fits");
    assert_eq!(climb.next_rung(), None);
}
