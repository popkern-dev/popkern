//! Piece serving decides by the contacts the contact reading carried,
//! never by a search of the body (W3e, PK-1317).

use popkern_core::geometry::{Point3, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::*;
use crate::error::ContactKind;

fn ball(r: f64, c: (f64, f64, f64)) -> BRep {
    BRep::sphere(r, Tolerance::default())
        .expect("sphere builds")
        .transform(&Transform3::translation(c.0, c.1, c.2))
        .expect("translates")
}

/// Two balls touching at the origin, side by side in one body: the
/// searches find the touch.
fn touching_balls() -> BRep {
    crate::operation::helpers::combine_breps(
        ball(1.0, (-1.0, 0.0, 0.0)),
        ball(1.0, (1.0, 0.0, 0.0)),
    )
    .expect("combines")
}

/// Pieces the contact reading found touching nowhere serve as one body
/// under the split policy and as they are under the general one, though
/// a search would find them touching; carried contacts split them
/// (recorded failing state: deciding by `touch_contacts`, the pieces
/// with no carried contact declined `SplitIntoBodies`).
#[test]
fn pieces_serve_by_their_carried_contacts() {
    let body = touching_balls();
    assert!(
        !crate::postprocess::split_pieces::touch_contacts(&body, &Tolerance::default()).is_empty(),
        "a search finds the touch"
    );
    let none = || Ok(Pieces::whole(body.clone()));
    assert!(serve_one(none(), NonManifoldPolicy::SplitToManifold).is_ok());
    assert_eq!(
        serve_bodies(none(), NonManifoldPolicy::SplitToManifold)
            .expect("serves")
            .len(),
        1
    );
    let general = serve_one(none(), NonManifoldPolicy::General).expect("serves");
    assert_ne!(
        general.body_kind(),
        popkern_core::topology::BodyKind::General
    );
    let touching = || {
        Ok(Pieces {
            body: body.clone(),
            contacts: vec![NonManifoldContact {
                kind: ContactKind::Vertex,
                location: Point3::new(0.0, 0.0, 0.0),
            }],
        })
    };
    assert!(matches!(
        serve_one(touching(), NonManifoldPolicy::SplitToManifold),
        Err(BoolError::SplitIntoBodies { .. })
    ));
    assert_eq!(
        serve_bodies(touching(), NonManifoldPolicy::SplitToManifold)
            .expect("serves")
            .len(),
        2
    );
}
