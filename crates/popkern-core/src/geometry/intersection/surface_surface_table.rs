//! The table of pairs: for every two kinds of surface, the ways of finding
//! where they meet, best first.
//!
//! [`ways`] is one `match` over both kinds, so a new kind of surface does
//! not compile until each of its pairs has an entry. The entry is climbed as
//! a ladder ([`PairRung`]). A way that is for another case of the pair (the
//! circles of two surfaces about one axis, where the axes stand apart) is
//! skipped. One that is for this case and gives no answer declines, saying
//! why, so a pair of simple surfaces that comes to be marched for any other
//! reason than that its entry says so has the reason in the decision log.

use super::{SurfaceSurfaceIntersection, SurfaceSurfaceIntersectionResult};
use crate::attempt::Climb;
use crate::error::CoreError;
use crate::geometry::intersection::plane_plane::try_plane_plane;
use crate::geometry::intersection::surface_surface_typed::SurfaceWindow;
use crate::geometry::intersection::swept_roots::{SweepDeclined, sweep_lines, sweep_ring};
use crate::geometry::intersection::{
    cone_cone_apex, cone_cone_coaxial, cylinder_cone, cylinder_cylinder, cylinder_sphere,
    iso_level_plane, plane_cone, plane_cylinder, plane_sphere, plane_torus, radial_level_curve,
    revolved_nurbs, sphere_cone, sphere_sphere, torus_coaxial,
};
use crate::geometry::same_place::windows_are_one;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::surface_kind::SurfaceKind;
use crate::mechanism::{Mechanism, enabled};
use crate::tolerance::Tolerance;

crate::ladder! {
    /// The ways of finding where two surfaces meet. None is weaker than
    /// another where it applies: every curve is held to both surfaces.
    pub(crate) enum PairRung: "surface pair", equal {
        /// A cut lying in a plane: a line, a conic, a ring's spiric.
        Section => "plane section",
        /// Two cylinders by the lines of the thinner one.
        Rulings => "rulings of two cylinders",
        /// Circles about an axis both surfaces are round.
        SharedAxis => "circles about one axis",
        /// Straight lines through a tip two cones share.
        SharedTip => "lines through one tip",
        /// Rows of a free-form net that the other surface runs along.
        IsoCurves => "rows of a control net",
        /// Where a free-form band is as far from an axis as a cylinder is.
        LevelCurve => "level curve about an axis",
        /// The two are one place.
        OnePlace => "one place",
        /// The lines of one run through the other.
        SweptLines => "swept lines",
        /// The circles of a ring run through the other.
        SweptCircles => "swept circles",
        /// Followed step by step from seeds.
        March => "march",
    }
}

/// The entry of a pair of kinds, the same whichever is named first.
pub(crate) fn ways(first: SurfaceKind, second: SurfaceKind) -> &'static [PairRung] {
    use PairRung as R;
    use SurfaceKind as K;
    match (first, second) {
        (K::Plane, K::Plane) => &[R::Section],
        (K::Plane, K::Cylinder | K::Cone | K::Sphere | K::Torus)
        | (K::Cylinder | K::Cone | K::Sphere | K::Torus, K::Plane)
        | (K::Sphere, K::Sphere) => &[R::Section, R::OnePlace, R::March],
        (K::Plane, K::Nurbs) | (K::Nurbs, K::Plane) => {
            &[R::SharedAxis, R::IsoCurves, R::OnePlace, R::March]
        }
        (K::Cylinder, K::Cylinder) => &[R::Rulings, R::OnePlace, R::March],
        (K::Cylinder, K::Cone | K::Sphere)
        | (K::Cone | K::Sphere, K::Cylinder)
        | (K::Cone, K::Sphere)
        | (K::Sphere, K::Cone) => &[R::SharedAxis, R::OnePlace, R::SweptLines, R::March],
        (K::Cone, K::Cone) => &[
            R::SharedTip,
            R::SharedAxis,
            R::OnePlace,
            R::SweptLines,
            R::March,
        ],
        (K::Torus, K::Cylinder | K::Cone | K::Sphere)
        | (K::Cylinder | K::Cone | K::Sphere, K::Torus) => {
            &[R::SharedAxis, R::OnePlace, R::SweptCircles, R::March]
        }
        // An equation of degree eight, past what the root solver takes.
        (K::Torus, K::Torus) => &[R::SharedAxis, R::OnePlace, R::March],
        (K::Cylinder | K::Cone, K::Nurbs) | (K::Nurbs, K::Cylinder | K::Cone) => {
            &[R::SharedAxis, R::LevelCurve, R::OnePlace, R::March]
        }
        (K::Sphere, K::Nurbs) | (K::Nurbs, K::Sphere) => &[R::SharedAxis, R::OnePlace, R::March],
        (K::Torus | K::Nurbs, K::Nurbs)
        | (K::Nurbs, K::Torus)
        | (
            K::Plane
            | K::Cylinder
            | K::Cone
            | K::Sphere
            | K::Torus
            | K::Nurbs
            | K::Gregory
            | K::PolyhedralSpline,
            K::Gregory | K::PolyhedralSpline,
        )
        | (
            K::Gregory | K::PolyhedralSpline,
            K::Plane | K::Cylinder | K::Cone | K::Sphere | K::Torus | K::Nurbs,
        ) => &[R::OnePlace, R::March],
    }
}

/// What a way answered.
enum Told {
    Found(Vec<SurfaceSurfaceIntersection>),
    /// The pair does not stand the way this is for.
    NotHere(&'static str),
    /// It is for this pair, and gave no answer.
    Gave(NoAnswer),
}

/// Why a way that is for the pair gave no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub(crate) enum NoAnswer {
    /// The formula's numbers are too close to a change of case.
    #[error("too close to a change of case for the formula")]
    NoFormula,
    /// The sweep said why.
    #[error(transparent)]
    Sweep(#[from] SweepDeclined),
}

/// Where two surfaces meet, by the first of their ways that answers; `march`
/// is the last.
pub(super) fn by_the_table(
    first: SurfaceWindow<'_>,
    second: SurfaceWindow<'_>,
    tolerance: &Tolerance,
    march: &dyn Fn() -> Result<SurfaceSurfaceIntersectionResult, CoreError>,
) -> Result<SurfaceSurfaceIntersectionResult, CoreError> {
    let mut climb = Climb::new(ways(first.0.kind(), second.0.kind()));
    while let Some(rung) = climb.next_rung() {
        let answer = match rung {
            PairRung::March => march()
                .map(|m| Told::Found(proved(m.intersections, (first.0, second.0), tolerance))),
            PairRung::Section
            | PairRung::Rulings
            | PairRung::SharedAxis
            | PairRung::SharedTip
            | PairRung::IsoCurves
            | PairRung::LevelCurve
            | PairRung::OnePlace
            | PairRung::SweptLines
            | PairRung::SweptCircles => formula(rung, first, second, tolerance),
        };
        match answer {
            Ok(Told::Found(intersections)) => {
                climb.served();
                return Ok(SurfaceSurfaceIntersectionResult { intersections });
            }
            Ok(Told::NotHere(why)) => climb.skipped(why),
            Ok(Told::Gave(why)) => climb.declined(why.to_string()),
            Err(e) => {
                climb.answered(e.to_string());
                return Err(e);
            }
        }
    }
    // Every entry ends in a way that answers; only a test turns that off.
    Ok(SurfaceSurfaceIntersectionResult {
        intersections: Vec::new(),
    })
}

/// The followed curves, each with the bound proved on it where there is one.
fn proved(
    found: Vec<SurfaceSurfaceIntersection>,
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    tolerance: &Tolerance,
) -> Vec<SurfaceSurfaceIntersection> {
    let one = |i| match i {
        SurfaceSurfaceIntersection::Curve(c) => {
            SurfaceSurfaceIntersection::Curve(Box::new(c.certified(surfaces, tolerance)))
        }
        region @ SurfaceSurfaceIntersection::CoincidentRegion { .. } => region,
    };
    found.into_iter().map(one).collect()
}

/// The answer of one way but the march.
fn formula(
    rung: PairRung,
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    tolerance: &Tolerance,
) -> Result<Told, CoreError> {
    let always = |found: Option<Vec<_>>| found.map_or(Told::Gave(NoAnswer::NoFormula), Told::Found);
    let sometimes = |found: Option<Vec<_>>, why| found.map_or(Told::NotHere(why), Told::Found);
    let swept = |found: Result<Vec<_>, SweepDeclined>| match found {
        Ok(found) => Told::Found(found),
        Err(why) => Told::Gave(why.into()),
    };
    let of_ring = [s1, s2].iter().any(|s| s.kind() == SurfaceKind::Torus);
    // Only a test measuring the ring's formulas against the march.
    let rings_off = of_ring && !enabled(Mechanism::AnalyticTorusIntersection);
    Ok(match rung {
        PairRung::Section | PairRung::SharedAxis | PairRung::SweptCircles if rings_off => {
            Told::NotHere("turned off")
        }
        PairRung::Section => always(section((s1, w1), (s2, w2), tolerance)?),
        PairRung::Rulings => always(cylinder_cylinder::try_cylinder_cylinder(
            s1, w1.1, s2, w2.1, tolerance,
        )),
        PairRung::SharedAxis => sometimes(
            shared_axis((s1, w1), (s2, w2), tolerance),
            "the two are not round one axis",
        ),
        PairRung::SharedTip => sometimes(
            cone_cone_apex::try_cone_cone_apex(s1, w1, s2, w2, tolerance),
            "the tips stand apart",
        ),
        PairRung::IsoCurves => sometimes(
            iso_level_plane::try_iso_level_plane(s1, w1, s2, w2, tolerance),
            "the rows of the net do not stand level",
        ),
        PairRung::LevelCurve => sometimes(
            radial_level_curve::try_radial_level_curve(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance),
            "the band does not wind round the axis",
        ),
        PairRung::OnePlace => {
            if windows_are_one((s1, w1), (s2, w2), tolerance.linear_reach()) {
                Told::Found(vec![SurfaceSurfaceIntersection::CoincidentRegion {
                    u1_range: w1.0,
                    v1_range: w1.1,
                    u2_range: w2.0,
                    v2_range: w2.1,
                }])
            } else {
                Told::NotHere("the two are not one place")
            }
        }
        PairRung::SweptLines => swept(sweep_lines((s1, w1), (s2, w2), tolerance)),
        PairRung::SweptCircles => swept(sweep_ring((s1, w1), (s2, w2), tolerance)),
        PairRung::March => Told::NotHere("followed by the caller"),
    })
}

/// A plane's cut of a simple surface, or two balls', which lies in a plane.
fn section(
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    tolerance: &Tolerance,
) -> Result<Option<Vec<SurfaceSurfaceIntersection>>, CoreError> {
    if let (
        SurfaceGeometry::Plane {
            origin: o1,
            normal: n1,
            u_axis: ua1,
            v_axis: va1,
        },
        SurfaceGeometry::Plane {
            origin: o2,
            normal: n2,
            u_axis: ua2,
            v_axis: va2,
        },
    ) = (s1, s2)
    {
        return try_plane_plane(
            *o1, *n1, *ua1, *va1, w1.0, w1.1, *o2, *n2, *ua2, *va2, w2.0, w2.1, tolerance,
        )
        .map(Some);
    }
    use SurfaceKind as K;
    Ok(match (s1.kind(), s2.kind()) {
        (K::Sphere, K::Sphere) => sphere_sphere::try_sphere_sphere(s1, s2, tolerance),
        (K::Cylinder, _) | (_, K::Cylinder) => {
            plane_cylinder::try_plane_cylinder(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (K::Cone, _) | (_, K::Cone) => {
            plane_cone::try_plane_cone(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (K::Sphere, _) | (_, K::Sphere) => {
            plane_sphere::try_plane_sphere(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (K::Torus, _) | (_, K::Torus) => {
            plane_torus::try_plane_torus(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (
            K::Plane | K::Nurbs | K::Gregory | K::PolyhedralSpline,
            K::Plane | K::Nurbs | K::Gregory | K::PolyhedralSpline,
        ) => None,
    })
}

/// Circles about an axis both surfaces are round.
fn shared_axis(
    (s1, w1): SurfaceWindow<'_>,
    (s2, w2): SurfaceWindow<'_>,
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    use SurfaceKind as K;
    match (s1.kind(), s2.kind()) {
        (K::Torus, _) | (_, K::Torus) => {
            torus_coaxial::try_torus_coaxial(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (K::Nurbs, _) | (_, K::Nurbs) => {
            revolved_nurbs::try_revolved_nurbs(s1, w1, s2, w2, tolerance)
        }
        (K::Cylinder, K::Cone) | (K::Cone, K::Cylinder) => {
            cylinder_cone::try_cylinder_cone(s1, w1.0, w1.1, s2, w2.0, w2.1, tolerance)
        }
        (K::Cylinder, K::Sphere) | (K::Sphere, K::Cylinder) => {
            cylinder_sphere::try_cylinder_sphere(s1, w1, s2, w2, tolerance)
        }
        (K::Cone, K::Sphere) | (K::Sphere, K::Cone) => {
            sphere_cone::try_sphere_cone(s1, s2, (w1.1, w2.1), tolerance)
        }
        (K::Cone, K::Cone) => {
            cone_cone_coaxial::try_cone_cone_coaxial((s1, w1), (s2, w2), tolerance)
        }
        (
            K::Plane | K::Cylinder | K::Cone | K::Sphere | K::Gregory | K::PolyhedralSpline,
            K::Plane | K::Cylinder | K::Cone | K::Sphere | K::Gregory | K::PolyhedralSpline,
        ) => None,
    }
}

#[cfg(test)]
#[path = "surface_surface_table_tests.rs"]
mod tests;
