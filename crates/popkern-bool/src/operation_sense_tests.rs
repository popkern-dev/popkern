use super::*;
use popkern_core::decision;

/// Two overlapping cubes, the second turned inward.
fn mixed_pair() -> (BRep, BRep) {
    let cube = BRep::unit_cube().expect("cube");
    let sense = |b: &BRep| {
        let (f, _) = b.faces.iter().next().expect("a face");
        b.component_material_sense(f)
    };
    let mut other = cube.clone();
    other.reverse_body_orientation();
    assert_ne!(sense(&cube), sense(&other));
    (cube, other)
}

fn failed() -> BoolError {
    BoolError::ValidationFailed(crate::error::ResultFault::Open { sides: 1 })
}

/// A cancel in the reversed pair's run is a cancel, not the first run's
/// decline.
#[test]
fn a_cancel_during_the_reversed_run_is_a_cancel() {
    let (a, b) = mixed_pair();
    let ran = in_either_sense(&a, &b, &Tolerance::default(), |rung, _, _| {
        Err(match rung {
            SenseRung::AsGiven => failed(),
            SenseRung::InwardReversed => BoolError::Cancelled,
        })
    });
    assert!(matches!(ran, Err(BoolError::Cancelled)), "{:?}", ran.err());
}

/// The reversed pair serves where the given one declines, and its climb
/// is one of equals; a pair of one sense is not run twice.
#[test]
fn the_reversed_pair_serves_for_a_mixed_one_only() {
    let (a, b) = mixed_pair();
    let run = |b: &BRep| {
        decision::record(|| {
            in_either_sense(&a, b, &Tolerance::default(), |rung, a, _| match rung {
                SenseRung::AsGiven => Err(failed()),
                SenseRung::InwardReversed => Ok((a.clone(), Default::default())),
            })
        })
    };
    let (served, log) = run(&b);
    assert!(served.is_ok());
    let climb = log.climbs_of("operand senses").next().expect("a climb");
    assert_eq!(climb.served(), Some("inward operand reversed"));
    assert!(climb.equal);
    let (declined, _) = run(&a.clone());
    assert!(
        matches!(declined, Err(BoolError::ValidationFailed(_))),
        "the given pair's decline"
    );
}
