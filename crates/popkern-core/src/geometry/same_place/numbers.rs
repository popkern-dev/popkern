//! The gap between two simple surfaces of one kind, from their numbers.

use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};

/// Directions turned further than this are not compared: the surfaces are
/// not one place over anything worth asking about.
const TURNED: f64 = 0.1;

/// The farthest any point of `a` within `radius` of `centre` can lie from
/// `b`: a bound, from the differences of the two surfaces' numbers. `None`
/// for two kinds, for a spline, and for directions far apart.
pub(super) fn gap(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    centre: Point3,
    radius: f64,
) -> Option<f64> {
    use SurfaceGeometry as S;
    match (a, b) {
        (
            S::Plane {
                origin: o1,
                normal: n1,
                ..
            },
            S::Plane {
                origin: o2,
                normal: n2,
                ..
            },
        ) => {
            let (n1, n2) = (n1.normalized()?, n2.normalized()?);
            let turn = turn_between(n1, n2)?;
            // The point of `a` under the centre, and as far from it as the
            // ball goes.
            let under = centre - n1 * (centre - *o1).dot(&n1);
            Some((under - *o2).dot(&n2).abs() + radius * turn)
        }
        (
            S::Cylinder {
                origin: o1,
                axis: a1,
                radius: r1,
            },
            S::Cylinder {
                origin: o2,
                axis: a2,
                radius: r2,
            },
        ) => {
            let (a1, a2) = (a1.normalized()?, a2.normalized()?);
            let turn = turn_between(a1, a2)?;
            let on_axis = *o1 + a1 * (centre - *o1).dot(&a1);
            let off = on_axis - *o2;
            let beside = (off - a2 * off.dot(&a2)).length();
            Some(beside + radius * turn + (r1.abs() - r2.abs()).abs())
        }
        (
            S::Cone {
                apex: p1,
                axis: a1,
                half_angle: h1,
            },
            S::Cone {
                apex: p2,
                axis: a2,
                half_angle: h2,
            },
        ) => {
            let turn = turn_between(a1.normalized()?, a2.normalized()?)?;
            let along = centre.distance_to(p1) + radius;
            Some(p1.distance_to(p2) + along * (turn + (h1 - h2).abs()))
        }
        (
            S::Sphere {
                center: c1,
                radius: r1,
                ..
            },
            S::Sphere {
                center: c2,
                radius: r2,
                ..
            },
        ) => Some(c1.distance_to(c2) + (r1.abs() - r2.abs()).abs()),
        (
            S::Torus {
                center: c1,
                axis: a1,
                major_radius: big1,
                minor_radius: small1,
            },
            S::Torus {
                center: c2,
                axis: a2,
                major_radius: big2,
                minor_radius: small2,
            },
        ) => {
            let turn = turn_between(a1.normalized()?, a2.normalized()?)?;
            let radii = (big1 - big2).abs() + (small1.abs() - small2.abs()).abs();
            Some(c1.distance_to(c2) + big1.abs() * turn + radii)
        }
        // Two kinds have no numbers to compare, and a spline has none.
        (S::Plane { .. }, _)
        | (S::Cylinder { .. }, _)
        | (S::Cone { .. }, _)
        | (S::Sphere { .. }, _)
        | (S::Torus { .. }, _)
        | (S::Nurbs(_) | S::Gregory(_) | S::PolyhedralSpline(_), _) => None,
    }
}

/// The angle between two unit directions taken without their sense, no
/// smaller than it is; `None` when they are turned past [`TURNED`].
fn turn_between(a: Vec3, b: Vec3) -> Option<f64> {
    let b = if a.dot(&b) < 0.0 { -b } else { b };
    let chord = (a - b).length();
    // An angle is its chord and a little: under a part in 2000 more here.
    (chord <= TURNED).then_some(chord * 1.001)
}
