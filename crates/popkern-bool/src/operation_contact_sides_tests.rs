//! The no-intersection route reads how bodies lie from their touches
//! (W3d).

use super::{Decision, Relation, Sides, contact_sides, decide};
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn ball(r: f64, c: (f64, f64, f64)) -> BRep {
    BRep::sphere(r)
        .and_then(|b| b.transform(&Transform3::translation(c.0, c.1, c.2)))
        .expect("ball")
}

fn sides_of(a: &BRep, b: &BRep) -> Sides {
    let ix = crate::intersect::find_intersections(a, b, &Tolerance::default())
        .unwrap_or_else(|_| panic!("intersects"));
    assert!(ix.records.is_empty(), "the bodies only touch");
    assert!(!ix.contacts.is_empty(), "the touch is found");
    contact_sides(a, b, &ix.contacts)
}

/// Balls touching outside each other are apart; a ball touching a
/// larger one from inside lies in it, read either way round.
#[test]
fn a_touch_reads_how_the_bodies_lie() {
    let big = ball(2.0, (0.0, 0.0, 0.0));
    let beside = ball(1.0, (2.4, 1.8, 0.0));
    let inside = ball(1.0, (0.6, 0.8, 0.0));
    assert_eq!(sides_of(&big, &beside), Sides::Say(Relation::Apart));
    assert_eq!(sides_of(&big, &inside), Sides::Say(Relation::BInA));
    assert_eq!(sides_of(&inside, &big), Sides::Say(Relation::AInB));
}

/// The touches decide, the probes confirm. Recorded failing state:
/// before the touches were read, probes disagreeing (one ray misled)
/// declined `RelationUndecided` with an internal touch in hand (tier
/// I scenes QR-I 17917, RR-I 17561, QT-I 15938).
#[test]
fn the_touches_decide_and_the_probes_confirm() {
    let inside = Sides::Say(Relation::BInA);
    assert_eq!(decide(inside, None), Decision::Serve(Relation::BInA));
    assert_eq!(
        decide(inside, Some(Relation::BInA)),
        Decision::Serve(Relation::BInA)
    );
    assert_eq!(
        decide(inside, Some(Relation::Apart)),
        Decision::Contradicted
    );
    for sides in [Sides::Silent, Sides::Disagree] {
        assert_eq!(decide(sides, None), Decision::Probes);
        assert_eq!(decide(sides, Some(Relation::Apart)), Decision::Probes);
    }
}

/// The negative control (`Mechanism::ContactSides`): with the touches'
/// reading off, an internal touch no longer decides and the probes
/// decide alone, the recorded failing state's route (a misled ray
/// declining `RelationUndecided`).
#[test]
fn without_the_reading_the_probes_decide_alone() {
    use popkern_core::mechanism::{Mechanism, with_disabled};
    let inside = Sides::Say(Relation::BInA);
    with_disabled(&[Mechanism::ContactSides], || {
        assert_eq!(decide(inside, None), Decision::Probes);
        assert_eq!(decide(inside, Some(Relation::Apart)), Decision::Probes);
    });
}

/// Touches saying different relations were dropped without a word.
#[test]
fn touches_that_contradict_each_other_are_recorded() {
    use crate::decision::BoolDecision;
    let said = |sides| {
        popkern_core::decision::record(|| super::record_disagreement(sides, Some(Relation::Apart)))
            .1
            .details::<BoolDecision>()
            .filter(|d| {
                matches!(d, BoolDecision::TouchesDisagree { probed } if *probed == Some(Relation::Apart))
            })
            .count()
    };
    assert_eq!(said(Sides::Disagree), 1);
    assert_eq!(said(Sides::Silent), 0);
    assert_eq!(said(Sides::Say(Relation::Apart)), 0);
}

/// A ball face's outward normal is the radius at its chart's poles too,
/// where the partials alone give rounding. Recorded failing state: read
/// off the partials, a touch at a rounded box's corner pole was taken for
/// opposed normals and its union declined for a pinch it does not have
/// (generated scene 10113207).
#[test]
fn the_outward_normal_at_a_pole_is_the_radius() {
    use popkern_core::geometry::Point3;
    use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
    let mut body = ball(2.0, (0.0, 0.0, 0.0));
    let face = body.faces.keys().next().expect("face");
    let mut surface = body.faces[face].surface.clone().expect("surface");
    let (pi, turn) = (std::f64::consts::PI, std::f64::consts::TAU);
    surface.geometry =
        SurfaceGeometry::Nurbs(surface.geometry.to_nurbs_in_range((0.0, turn), (0.0, pi)));
    body.set_face_surface(face, Some(surface.clone()));
    for v in [0.0, 1e-9, 1.0, pi - 1e-9, pi] {
        for u in [0.0, 0.7, 3.0] {
            let at = surface.geometry.point_at(u, v);
            let out = (at - Point3::new(0.0, 0.0, 0.0)) * 0.5;
            let (n, _) = super::outward(&body, face, (u, v)).expect("a normal");
            assert!(
                n.dot(&out) > 1.0 - 1e-6,
                "at ({u}, {v}): {n:?} against {out:?}"
            );
        }
    }
}
