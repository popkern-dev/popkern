//! Surface-surface intersection with its contacts (PK-1126, W3.6).
//!
//! The production entry for a boolean's face pairs: the curves where
//! two surfaces cross and the regions where they coincide, without the
//! closed curves that are a touch's tolerance band (a touch is a contact,
//! never a curve: [`touch_ring`]), and beside them the contacts, searched
//! as the caller's [`ContactSearchPolicy`] asks. One implementation
//! decides both, so a touch can never come back as a curve on one path
//! and a contact on another.
//!
//! [`intersect_surfaces`](super::surface_surface::intersect_surfaces) stays the raw curve solver this entry is built
//! from: its other callers (the setback corner dispatch, the Gregory
//! self-intersection check, blends, the validator's pair scan) take its
//! curves as they are, and the validator judges touch bands itself at
//! the body's tolerance, since it solves at a doubled one for speed and
//! would drop a real lens between the two.

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::intersection::contact_classify::ContactScale;
use crate::geometry::intersection::contact_discovery::{ContactSearch, find_surface_contacts};
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, SurfaceSurfaceIntersectionResult, intersect_surfaces_with_seeds,
};
use crate::geometry::intersection::touch_ring;
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;

/// The curves and coincident regions of a surface pair, and its
/// contacts.
#[derive(Debug, Clone)]
pub struct TypedSurfaceIntersection {
    /// The crossing curves and coincident regions: what
    /// [`intersect_surfaces`](super::surface_surface::intersect_surfaces) returns less the touch bands.
    pub curves: SurfaceSurfaceIntersectionResult,
    /// Where the surfaces touch, typed, and their near misses; `None`
    /// where the policy did not search.
    pub contacts: Option<ContactSearch>,
}

/// When [`intersect_surfaces_typed_with`] searches for contacts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactSearchPolicy {
    /// Always, beside any curves.
    Always,
    /// Only where the surfaces meet in no curve: a pair meeting in a
    /// curve has its meetings as records (tangency design §4.8), so a
    /// boolean asks for contacts only of a pair that does not.
    WhereNoCurve,
    /// Never: the caller has proved the windows apart, or wants curves
    /// alone.
    Never,
}

/// What a typed solve takes besides the surfaces, their windows and the
/// tolerance.
#[derive(Debug, Clone, Copy)]
pub struct TypedIntersectionOptions<'a> {
    /// Points known to lie on the intersection (edge-face pierces), each
    /// marched like an interior seed
    /// ([`intersect_surfaces_with_seeds`]).
    pub seeds: &'a [Point3],
    /// The size of the faces meeting, the contact search's scale.
    pub extent: f64,
    /// When to search for contacts.
    pub contacts: ContactSearchPolicy,
}

/// [`intersect_surfaces`](super::surface_surface::intersect_surfaces) with the contacts, judged at `tolerance`'s
/// linear tolerance over `extent` (the size of the faces meeting),
/// searched always.
#[allow(clippy::too_many_arguments)]
pub fn intersect_surfaces_typed(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
    extent: f64,
) -> Result<TypedSurfaceIntersection, CoreError> {
    intersect_surfaces_typed_with(
        (surface1, (u1_range, v1_range)),
        (surface2, (u2_range, v2_range)),
        tolerance,
        TypedIntersectionOptions {
            seeds: &[],
            extent,
            contacts: ContactSearchPolicy::Always,
        },
    )
}

/// A surface and its parameter window.
pub type SurfaceWindow<'a> = (&'a SurfaceGeometry, ((f64, f64), (f64, f64)));

/// The typed solve of `s1` over `w1` against `s2` over `w2`: the curves
/// less the touch bands (each judged at `tolerance` over the windows'
/// size, [`touch_ring::is_touch_band`]), and the contacts as
/// `options.contacts` asks, judged at the linear tolerance over
/// `options.extent`.
pub fn intersect_surfaces_typed_with(
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    tolerance: &Tolerance,
    options: TypedIntersectionOptions<'_>,
) -> Result<TypedSurfaceIntersection, CoreError> {
    let mut curves = intersect_surfaces_with_seeds(
        s1,
        w1.0,
        w1.1,
        s2,
        w2.0,
        w2.1,
        tolerance,
        (options.seeds, &[]),
    )?;
    let ring_extent = touch_ring::window_extent(s1, w1).max(touch_ring::window_extent(s2, w2));
    let ring_scale = (tolerance.linear(), tolerance.linear_reach(), ring_extent);
    curves.intersections.retain(|i| match i {
        SurfaceSurfaceIntersection::Curve(c) => {
            !touch_ring::is_touch_band(c, (s1, w1), (s2, w2), ring_scale)
        }
        _ => true,
    });
    let search = match options.contacts {
        ContactSearchPolicy::Always => true,
        ContactSearchPolicy::WhereNoCurve => curves.intersections.is_empty(),
        ContactSearchPolicy::Never => false,
    };
    let mut contacts = search.then(|| {
        find_surface_contacts(
            s1,
            w1,
            s2,
            w2,
            ContactScale {
                linear: tolerance.linear(),
                extent: options.extent,
            },
        )
    });
    if let Some(found) = &contacts {
        let seeds = unmet_overlap_seeds((s1, w1), s2, found, &curves, tolerance);
        if !seeds.is_empty() {
            let seeds = (options.seeds, seeds.as_slice());
            curves =
                intersect_surfaces_with_seeds(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance, seeds)?;
            curves.intersections.retain(|i| match i {
                SurfaceSurfaceIntersection::Curve(c) => {
                    !touch_ring::is_touch_band(c, (s1, w1), (s2, w2), ring_scale)
                }
                _ => true,
            });
        }
    }
    if let Some(found) = &mut contacts {
        found
            .contacts
            .retain(|c| !rimmed_by_a_curve(c, &curves, tolerance.linear_reach()));
    }
    Ok(TypedSurfaceIntersection { curves, contacts })
}

/// Samples along a curve for [`rimmed_by_a_curve`].
const RIM_SAMPLES: usize = 16;

/// Linear reaches from a solved curve within which a loop's point is on it.
const MET_REACHES: f64 = 10.0;

/// Points on the loops round the overlaps past the tolerance the contact
/// search found (`found`'s near misses past the reach and deep extrema)
/// that no solved curve runs through:
/// the curve solve seeds from the faces' boxes and its own Newton, both
/// of which a loop a few tolerances deep can slip past, while the
/// contact search found its middle. Seeded, the solve traces the loop
/// (a NURBS tube holding a cylinder that pokes two tolerances out of it
/// met in curves only off both faces' trims, the pair's rescue never
/// ran, and the difference was served empty, scene 4937). A curve merely
/// passing near is another: asked within the contact grid's spacing, a
/// third of a unit on a whole torus, a curve off the trims hid the lens of
/// a cylinder poking two tolerances out of it (TY-I 4301). Empty when
/// every overlap is met, so the solve runs again only where one is not.
fn unmet_overlap_seeds(
    (s1, w1): SurfaceWindow<'_>,
    s2: &SurfaceGeometry,
    found: &ContactSearch,
    curves: &SurfaceSurfaceIntersectionResult,
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    use crate::geometry::curve::{CurveEval as _, closest_point_in_window};
    use crate::geometry::intersection::surface_surface::surface_surface_overlap_seed::overlap_loop_seeds;
    let past = |g: f64| !tolerance.within_linear(g.abs());
    if !found.near_misses.iter().any(|m| past(m.gap)) && found.deep_extrema.is_empty() {
        return Vec::new();
    }
    let near = MET_REACHES * tolerance.linear_reach();
    let met = |p: &Point3| {
        curves.intersections.iter().any(|i| match i {
            SurfaceSurfaceIntersection::Curve(c) => {
                let (t0, t1) = c.curve_3d.parameter_range();
                let t = closest_point_in_window(&c.curve_3d, p, t0, t1);
                c.curve_3d.point_at(t).distance_to(p) <= near
            }
            _ => false,
        })
    };
    overlap_loop_seeds((s1, w1), s2, found, |_| true, tolerance)
        .into_iter()
        .filter(|s| !met(&s.point))
        .collect()
}

/// Whether `contact`, a definite touch, is the middle of a lens one of
/// the kept `curves` closes round: every point of the curve within
/// twice `√(2·max(reach, |gap|)/λ)` of it (λ the weaker eigenvalue of
/// the relative curvature, as [`touch_ring::is_touch_band`] reads a
/// band). The curve was kept, so the lens is a secant (its depth at
/// least the tolerance) and its critical point is no touch: two balls
/// overlapping one tolerance deep keep their rim, and the contact search,
/// whose gap test is inclusive, reported their middle as a touch too,
/// which declined the common non-manifold where it has no inside (the
/// scripted thin lens). One pair's touch is a curve or a contact, never
/// both.
fn rimmed_by_a_curve(
    contact: &crate::geometry::intersection::contact_discovery::SurfaceContact,
    curves: &SurfaceSurfaceIntersectionResult,
    reach: f64,
) -> bool {
    use crate::geometry::curve::CurveEval as _;
    use crate::geometry::intersection::contact_classify::SurfaceContactKind;
    if !matches!(
        contact.classification.kind,
        SurfaceContactKind::TangentPoint { .. }
    ) {
        return false;
    }
    let Some(weakest) = contact
        .classification
        .eigenvalues
        .map(|[a, b]| a.abs().min(b.abs()))
        .filter(|l| *l > 0.0)
    else {
        return false;
    };
    let band = 2.0 * (2.0 * reach.max(contact.gap.abs()) / weakest).sqrt();
    curves.intersections.iter().any(|i| match i {
        SurfaceSurfaceIntersection::Curve(c) => {
            let (t0, t1) = c.curve_3d.parameter_range();
            (0..=RIM_SAMPLES).all(|k| {
                let t = t0 + (t1 - t0) * k as f64 / RIM_SAMPLES as f64;
                c.curve_3d.point_at(t).distance_to(&contact.point) <= band
            })
        }
        _ => false,
    })
}

#[cfg(test)]
#[path = "surface_surface_typed_tests.rs"]
mod tests;
