//! G4: a line's solvers read its parameter as a length.

use super::dispatch;
use crate::geometry::curve::CurveGeometry;
use crate::geometry::intersection::SurfaceCurveIntersection;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

fn points(found: &[SurfaceCurveIntersection]) -> Vec<(f64, Point3)> {
    found
        .iter()
        .filter_map(|i| match i {
            SurfaceCurveIntersection::Point { t, point, .. } => Some((*t, *point)),
            _ => None,
        })
        .collect()
}

/// A line crossing a cone twice, spelled with a direction 1e-7 long
/// (a millimetre part's edge spelled from its vertices): the quadratic's
/// coefficients scale with the direction's square, and the degenerate
/// and tangent bands (`linear²`) read it as one root or none (the
/// failing state, before the dispatch solved on the unit direction).
/// Any spelling finds the same two crossings at the same places.
#[test]
fn a_short_line_direction_finds_the_crossings_a_unit_one_does() {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle: 0.5_f64.atan(),
    };
    let tol = Tolerance::default();
    let window = ((0.0, std::f64::consts::TAU), (0.0, 10.0));
    let origin = Point3::new(-2.0, 0.3, 2.0);
    let unit = Vec3::new(1.0, 0.0, 0.0);
    let reference = points(&dispatch(
        &cone,
        window.0,
        window.1,
        &CurveGeometry::Line {
            origin,
            direction: unit,
        },
        (0.0, 4.0),
        &tol,
        true,
    ));
    assert_eq!(reference.len(), 2, "{reference:?}");
    for scale in [1e-7, 1e-3, 1e3] {
        let found = points(&dispatch(
            &cone,
            window.0,
            window.1,
            &CurveGeometry::Line {
                origin,
                direction: unit * scale,
            },
            (0.0, 4.0 / scale),
            &tol,
            true,
        ));
        assert_eq!(found.len(), 2, "scale {scale}: {found:?}");
        for ((t, p), (t_ref, p_ref)) in found.iter().zip(&reference) {
            assert!(
                (t * scale - t_ref).abs() < 1e-9,
                "scale {scale}: t {t} vs {t_ref}"
            );
            assert!(p.distance_to(p_ref) < 1e-9, "scale {scale}");
        }
    }
}
