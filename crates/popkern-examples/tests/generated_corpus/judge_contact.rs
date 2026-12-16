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
/// 3.4e-7 apart, closing at a second crossing). The kernel's event alone
/// excuses nothing: the wedges are measured too ([`wedge_too_thin`]; 4330's
/// thinnest stands 1.24 tolerances open where a rim ends it, and its
/// decline is right though a sliver beside the touch was dropped).
/// Reads the boolean's sub-tolerance decisions from `decisions`.
pub fn unless_wedge_vanished(
    want: super::judge::Want,
    placed: &super::scene::Placed,
    scene: &super::scene::Scene,
    decisions: &popkern_core::decision::DecisionLog,
) -> super::judge::Want {
    let events = popkern_bool::decision::BoolDecision::sub_tolerance(decisions);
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
    if vanished && wedge_too_thin(placed, scene) {
        super::judge::Want::Body(None)
    } else {
        want
    }
}

/// Whether `scene` is a tangent crossing at a point (a `V` cell) one of
/// whose wedges has no inside ([`wedges_open`]).
pub fn wedge_too_thin(placed: &super::scene::Placed, scene: &super::scene::Scene) -> bool {
    let linear = popkern_core::tolerance::Tolerance::default().linear();
    scene.cell.config == super::scene::Config::V
        && scene.curve.is_empty()
        && scene.contact.is_some_and(|c| {
            !wedges_open(
                (&placed.a, &placed.b),
                Point3::new(c[0], c[1], c[2]),
                linear,
            )
        })
}

/// Whether the operands' surfaces part into at least four wedges round
/// `contact`, each with an inside: along each of 72 directions in the
/// tangent plane the gap is read outward until the surfaces stand more
/// than `linear` apart, both still carrying faces there, and the signs
/// met round the circle change at least four times. Where an operand's
/// edge, or the gap's own return, ends a wedge thinner than that, its
/// material or void has no inside at the resolution (PK-1131) and the
/// tangent crossing pinches nothing: a body served there is as right as
/// a decline (measured, thickest point of the thinnest wedge in
/// tolerances: 15971 0.04, 7698 0.13, 2310 0.55, 8853 0.57, 3030 0.88).
fn wedges_open((a, b): (&BRep, &BRep), contact: Point3, linear: f64) -> bool {
    let nearest = |body: &BRep| {
        body.faces
            .iter()
            .filter_map(|(h, f)| {
                let s = &f.surface.as_ref()?.geometry;
                let (u, v) = s.closest_point(&contact)?;
                let inside = body.face_uv_trim_containment(h, s, u, v)?;
                let d = s.point_at(u, v).distance_to(&contact);
                (inside != FaceUvContainment::Outside).then_some((d, s.clone()))
            })
            .min_by(|x, y| x.0.total_cmp(&y.0))
            .map(|x| x.1)
    };
    let (Some(sa), Some(sb)) = (nearest(a), nearest(b)) else {
        return true;
    };
    let Some(n) = sa
        .closest_point(&contact)
        .and_then(|(u, v)| sa.normal_at(u, v).normalized())
    else {
        return true;
    };
    let (x, y) = popkern_core::geometry::analytic_surfaces::orthonormal_basis(n);
    let carries = |body: &BRep, s: &popkern_core::geometry::SurfaceGeometry, q: &Point3| {
        s.closest_point(q).is_some_and(|(u, v)| {
            body.faces.iter().any(|(h, f)| {
                f.surface.as_ref().is_some_and(|g| g.geometry == *s)
                    && !matches!(
                        body.face_uv_trim_containment(h, s, u, v),
                        None | Some(FaceUvContainment::Outside)
                    )
            })
        })
    };
    let height = |s: &popkern_core::geometry::SurfaceGeometry, q: &Point3| {
        s.closest_point(q)
            .map(|(u, v)| (s.point_at(u, v) - *q).dot(&n))
    };
    let size = |body: &BRep| {
        body.vertices
            .values()
            .map(|v| v.position.distance_to(&contact))
            .fold(0.0, f64::max)
    };
    let far = size(a).min(size(b));
    let opens = |d: popkern_core::geometry::Vec3| -> Option<bool> {
        let mut r = linear;
        while r <= far {
            let q = contact + d * r;
            if !carries(a, &sa, &q) || !carries(b, &sb, &q) {
                return None;
            }
            let g = height(&sb, &q)? - height(&sa, &q)?;
            if g.abs() > linear {
                return Some(g > 0.0);
            }
            r *= 1.2;
        }
        None
    };
    let signs: Vec<bool> = (0..72)
        .filter_map(|k| {
            let t = f64::from(k) * std::f64::consts::TAU / 72.0;
            opens(x * t.cos() + y * t.sin())
        })
        .collect();
    let turns = (0..signs.len())
        .filter(|&i| signs[i] != signs[(i + 1) % signs.len()])
        .count();
    turns >= 4
}
