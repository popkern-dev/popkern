//! Where a declined result's contact may lie (design §6.2).
//!
//! A touch is located only as well as its tangency conditions it: the
//! operands' gap grows with the square of the distance from the touch,
//! so it stays under the tolerance ε over a patch √(2εL) across (L the
//! scene's scale, its operands' curvature radius), and the kernel's
//! vertex identity may place the contact's vertex anywhere it lies on
//! both operands there (a tangent crossing 1e-5 off a sphere's seam
//! joins the seam's crossing vertex, generated corpus SW-V scene 836).
//! A contact is on the scene's touch when it lies within the fixed reach
//! of it, or inside that patch on both operands' surfaces within a
//! vertex's reach (twice the linear tolerance), measured exactly on the
//! faces, inside their trims.

use popkern_core::geometry::Point3;
use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::topology::BRep;
use popkern_core::validation::FaceUvContainment;

/// Distance from `q` to `body`'s faces, read on each face's surface at
/// the closest point inside its trim; `None` when no face's closest
/// point lies inside it.
pub fn boundary_distance(body: &BRep, q: Point3) -> Option<f64> {
    body.faces
        .iter()
        .filter_map(|(fh, f)| {
            let s = f.surface.as_ref()?;
            let (u, v) = s.geometry.closest_point(&q)?;
            match body.face_uv_trim_containment(fh, &s.geometry, u, v) {
                None | Some(FaceUvContainment::Outside) => None,
                Some(_) => Some(s.geometry.point_at(u, v).distance_to(&q)),
            }
        })
        .min_by(f64::total_cmp)
}

/// Whether contact `q` lies on the touch at `contact` (see the module
/// doc): `reach` the fixed reach, `linear` the tolerance, `scale` the
/// scene's.
pub fn on_touch(
    (a, b): (&BRep, &BRep),
    q: Point3,
    contact: Point3,
    (reach, linear, scale): (f64, f64, f64),
) -> bool {
    let d = q.distance_to(&contact);
    if d <= reach {
        return true;
    }
    let patch = (2.0 * linear * scale).sqrt();
    let on = |body: &BRep| boundary_distance(body, q).is_some_and(|g| g <= 2.0 * linear);
    d <= patch && on(a) && on(b)
}

/// `want`, except a non-manifold decline where the boolean just run
/// dropped a piece of its result thinner than the tolerance everywhere
/// on the scene's touch (a `PieceVanished` sub-tolerance event
/// [`on_touch`]): a body the identities decide. A tangent crossing's
/// wedges pinch at the touch only while both have an inside; one whose
/// arms close again inside the touch's patch, its faces under the
/// tolerance apart throughout, has none at the resolution (PK-1131)
/// (measured: 963, B − A's wedge a lens 3.8e-5 long, its faces at most
/// 3.4e-7 apart, closing at a second crossing). Drains the process's
/// sub-tolerance events.
pub fn unless_wedge_vanished(
    want: super::judge::Want,
    placed: &super::scene::Placed,
    scene: &super::scene::Scene,
) -> super::judge::Want {
    let events = popkern_bool::sub_tolerance::take_sub_tolerance_events();
    if want != super::judge::Want::NonManifold {
        return want;
    }
    let linear = popkern_core::tolerance::Tolerance::default().linear();
    let reach = 1e-5 * scene.scale.max(1.0);
    let vanished = scene.contact.is_some_and(|c| {
        let c = Point3::new(c[0], c[1], c[2]);
        events.iter().any(|e| {
            e.kind == popkern_bool::sub_tolerance::SubToleranceKind::PieceVanished
                && on_touch(
                    (&placed.a, &placed.b),
                    e.location,
                    c,
                    (reach, linear, scene.scale),
                )
        })
    });
    if vanished {
        super::judge::Want::Body(None)
    } else {
        want
    }
}
