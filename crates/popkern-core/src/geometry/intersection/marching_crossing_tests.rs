use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// A cylinder of radius 8e-4 and a cone tangent to it at a point where
/// their relative curvature has both signs: four arms leave the crossing.
/// The march from a departure beside it round the large loop arrives back
/// along the fourth arm and closes on its start's ball (the step floored
/// at the band, a tenth of a millimetre); it must end at the crossing, as
/// the march back from the departure does, or its record's end dangles
/// 4.8e-5 from the node and the walk leaves it half registered (scene
/// 1060, all four booleans declined).
#[test]
fn a_loop_closing_through_a_tangent_crossing_ends_at_it() {
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(
            0.0015014233531051068,
            -0.001194603448653894,
            0.0001701610613009174,
        ),
        axis: Vec3::new(
            -0.8139997094111714,
            -0.03322174083795243,
            0.5799144669813164,
        ),
        radius: 0.0007999999999999999,
    };
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(
            0.003837244887331274,
            -0.0023165148495919185,
            0.00046659520856305624,
        ),
        axis: Vec3::new(
            -0.9176123447955811,
            0.3971037715339859,
            0.017209860901225435,
        ),
        half_angle: 0.3028848683749714,
    };
    let tau = std::f64::consts::TAU;
    assert_arms_meet(
        (&cylinder, ((0.0, tau), (-0.004, 0.006))),
        (&cone, ((0.0, tau), (0.0, 0.006552610922848043))),
    );
}

/// The same closing arm, the normals' sine 0.055 where it closes on its
/// start's ball, past the per-step crossing search's gate (0.05): the
/// closure searches whatever the sine (scene 1055, 4.8e-5 short).
#[test]
fn a_loop_closing_past_the_near_tangent_gate_ends_at_its_crossing() {
    let cylinder = SurfaceGeometry::Cylinder {
        origin: Point3::new(
            0.0016354828377453151,
            0.0019679592928892216,
            -0.0035503922565388673,
        ),
        axis: Vec3::new(
            0.020119593900690288,
            -0.4744714753111726,
            0.8800409201038952,
        ),
        radius: 0.001,
    };
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(
            0.004051277260672164,
            0.001817299038779987,
            -0.0032898989319076533,
        ),
        axis: Vec3::new(
            -0.9374646136718934,
            -0.2455961426688198,
            0.24666299442600695,
        ),
        half_angle: 0.3028848683749714,
    };
    let tau = std::f64::consts::TAU;
    assert_arms_meet(
        (
            &cylinder,
            ((0.0, tau), (-0.005000000000000001, 0.0075000000000000015)),
        ),
        (&cone, ((0.0, tau), (0.0, 0.006552610922848045))),
    );
}

type Window = ((f64, f64), (f64, f64));

/// Every open curve of the pair ends where another does (a crossing, a
/// seam split): no arm dangles.
fn assert_arms_meet(a: (&SurfaceGeometry, Window), b: (&SurfaceGeometry, Window)) {
    let tol = Tolerance::default();
    let result = intersect_surfaces(a.0, a.1.0, a.1.1, b.0, b.1.0, b.1.1, &tol)
        .expect("the pair intersects");
    let ends: Vec<(usize, Point3)> = result
        .intersections
        .iter()
        .enumerate()
        .filter_map(|(k, i)| match i {
            SurfaceSurfaceIntersection::Curve(c) if !c.is_closed => {
                let (t0, t1) = c.curve_3d.parameter_range();
                Some([(k, c.curve_3d.point_at(t0)), (k, c.curve_3d.point_at(t1))])
            }
            _ => None,
        })
        .flatten()
        .collect();
    assert!(!ends.is_empty(), "the arms are open curves");
    for (i, (k, p)) in ends.iter().enumerate() {
        let met = ends
            .iter()
            .enumerate()
            .any(|(j, (_, q))| j != i && tol.within_linear(p.distance_to(q)));
        assert!(met, "curve {k}'s end {p:?} meets no other end");
    }
}
