use std::collections::HashMap;

use popkern_core::topology::BRep;
use popkern_core::topology::entity_history::Origin;

use super::*;
use crate::feature_pieces::PieceRule;

fn answered(feature: &Feature, given: &mut BRep, result: impl FnOnce(&BRep) -> BRep) -> BRep {
    let step = Given::take(given);
    let mut result = result(given);
    let none = WorkingBodies::shared(HashMap::default());
    let mut effects = ExecuteSideEffects::empty();
    let tolerance = Tolerance::default();
    step.answer(feature, &mut result, &mut effects, &none, &tolerance);
    result
}

/// A feature that ran two operations, the second on the first's result,
/// answers for the body it was given and not for the one in between.
#[test]
fn a_result_answers_for_the_body_the_feature_was_given() {
    let feature = Feature::KeepPieces {
        rule: PieceRule::All,
    };
    let mut cube = BRep::unit_cube().expect("cube");
    let was = cube.identity();
    let result = answered(&feature, &mut cube, |now| {
        let once = now.clone().as_result();
        once.clone().as_result().after(&once)
    });
    for face in result.faces.keys() {
        let Origin::Piece(of) = result.origin(face.into()) else {
            panic!("{face:?} kept");
        };
        assert_eq!((of[0].body, of[0].entity), (was, face.into()));
    }
}

/// A feature built of a recipe owes nothing to the body it replaces.
#[test]
fn a_recipe_makes_everything_new() {
    let mut cube = BRep::unit_cube().expect("cube");
    let feature = Feature::RawBody {
        snapshot: Box::new(cube.clone()),
        origin: crate::feature_snapshot::SnapshotOrigin::Polyhedron,
    };
    let result = answered(&feature, &mut cube, Clone::clone);
    assert!(
        result
            .faces
            .keys()
            .all(|f| result.origin(f.into()) == Origin::New)
    );
}
