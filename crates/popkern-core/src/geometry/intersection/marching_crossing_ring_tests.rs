use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// A ball of radius 1.4 and a bicubic sheet crossing it tangentially at
/// one point (the generated corpus's scene 833): the relative curvature's
/// smaller eigenvalue makes the zone 1.2e-2 wide, and the two branch
/// halves on one side bend away from their tangents within it. All four
/// arms leave the crossing. Before the ring reading the tangent seeds of
/// those two halves gave out, the trace was one lobe of the figure eight
/// and two arms met the crossing (recorded failing state). The scene's own
/// ball, 1.4, reaches 5e-7 into the sheet: a crossing at the resolution it was
/// found at, fifty resolutions past one now, where two branches pass each
/// other and no arm ends. Here the ball just touches.
#[test]
fn branch_halves_bending_within_the_zone_leave_the_crossing() {
    assert_eq!(
        arms_at_the_crossing(1.3999994999999998),
        4,
        "arms leaving the crossing"
    );
    assert_eq!(arms_at_the_crossing(1.4), 0, "branches passing each other");
}

/// The curve ends within 1e-4 of where a ball of `radius` comes nearest to
/// touching the sheet.
fn arms_at_the_crossing(radius: f64) -> usize {
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius,
        axis: Vec3::new(0.0, 0.0, 1.0),
    };
    let cubic = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let sheet = SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: cubic.clone(),
        knots_v: cubic,
        control_points: vec![
            Point3::new(1.6861057904178498, -0.3064002784951926, 0.10784035007828824),
            Point3::new(1.326291652664506, -0.5899788721715741, -0.46186256541871684),
            Point3::new(0.9116854412463452, -0.6870633837240752, -0.984472105624917),
            Point3::new(
                0.38749508249855036,
                -0.41115973102881503,
                -1.4128948952495077,
            ),
            Point3::new(1.2764401182203062, -0.7336946923047154, 0.4739523075374177),
            Point3::new(
                1.0536061646290047,
                -1.4835084912907983,
                -0.21348404618659977,
            ),
            Point3::new(0.5568118427136184, -1.3008518796574784, -0.6654535234565926),
            Point3::new(
                -0.022170589698993437,
                -0.8384541448383379,
                -1.0467829377903781,
            ),
            Point3::new(0.7845863355255371, -0.8812479829284177, 0.9107043279327542),
            Point3::new(0.5617523819342356, -1.6310617819145004, 0.22326797420873698),
            Point3::new(0.2019382441808915, -1.9146403755908818, -0.3464349412882681),
            Point3::new(
                -0.45923229872894544,
                -1.1725015175859206,
                -0.6571242926858465,
            ),
            Point3::new(0.26533651599835956, -0.9355542324901797, 1.3710030359734937),
            Point3::new(-0.09447762175498442, -1.219132826166561, 0.8013001204764886),
            Point3::new(-0.4816877963407368, -1.4094643787810024, 0.2551438926248859),
            Point3::new(
                -0.9784821182561232,
                -1.2268077671476825,
                -0.19682558464510705,
            ),
        ],
        num_u: 4,
        num_v: 4,
        weights: vec![1.0; 16],
    });
    let crossing = Point3::new(
        0.5189523811967444,
        -1.3001718926587933,
        0.015494372866616726,
    );
    let tol = Tolerance::default();
    let tau = std::f64::consts::TAU;
    let pi = std::f64::consts::PI;
    let result = intersect_surfaces(
        &ball,
        (0.0, tau),
        (0.0, pi),
        &sheet,
        (0.0, 1.0),
        (0.0, 1.0),
        &tol,
    )
    .expect("the pair intersects");
    result
        .intersections
        .iter()
        .filter_map(|i| match i {
            SurfaceSurfaceIntersection::Curve(c) => Some(c),
            _ => None,
        })
        .flat_map(|c| {
            let (t0, t1) = c.curve_3d.parameter_range();
            [c.curve_3d.point_at(t0), c.curve_3d.point_at(t1)]
        })
        .filter(|p| p.distance_to(&crossing) < 1e-4)
        .count()
}
