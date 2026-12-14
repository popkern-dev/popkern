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

/// A ball and a thinner rod tangent inside it at its pole cross there:
/// four arms. Marched from far off, in either operand order, the trace
/// ends at the crossing on reaching it, never turning back. The classifier
/// had no curvature at the pole and left the crossing undecided; the march
/// stepped over it, the normals' cross product pointed back past it, and
/// the trace ran between the two points either side (generated corpus YS-V
/// 3932, PK-1397).
#[test]
fn a_march_reaching_a_crossing_on_a_pole_ends_at_it() {
    use crate::geometry::intersection::degeneracy::RobustDegeneracyHandler;
    use crate::geometry::intersection::marching::{MarchEnd, MarchSample, march_one_direction};
    use crate::geometry::surface::SurfaceEval;
    let tol = Tolerance::default();
    let (tau, pi) = (std::f64::consts::TAU, std::f64::consts::PI);
    let pole = Point3::new(0.0, 0.0, 1.0);
    for tilt in [0.0, 5e-7, 3e-4] {
        let ball = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, 0.0),
            radius: 1.0,
            // The chart's pole a hair off the tangency.
            axis: Vec3::new(f64::sin(tilt), 0.0, f64::cos(tilt)),
        };
        let r = 0.8;
        let rod = SurfaceGeometry::Cylinder {
            origin: Point3::new(0.0, 0.0, 1.0 - r),
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: r,
        };
        // On both: round the rod by `a` from the pole.
        let a = 1.1_f64;
        let (x, z) = (r * a.sin(), 1.0 - r + r * a.cos());
        let from = Point3::new(x, (1.0 - x * x - z * z).sqrt(), z);
        let (b, c) = ((0.0, tau), (0.0, pi));
        let wide = ((0.0, tau), (-2.0, 2.0));
        for (s1, w1, s2, w2) in [(&rod, wide, &ball, (b, c)), (&ball, (b, c), &rod, wide)] {
            let (p, q) = (
                s1.closest_point(&from).unwrap(),
                s2.closest_point(&from).unwrap(),
            );
            let start = MarchSample {
                point: from,
                u1: p.0,
                v1: p.1,
                u2: q.0,
                v2: q.1,
            };
            for sign in [1.0, -1.0] {
                let (samples, end) = march_one_direction(
                    s1,
                    w1.0,
                    w1.1,
                    s2,
                    w2.0,
                    w2.1,
                    &start,
                    (sign, false),
                    &tol,
                    &RobustDegeneracyHandler,
                );
                let last = samples.last().unwrap().point;
                assert!(
                    end == MarchEnd::Node && last.distance_to(&pole) < 1e-6,
                    "tilt {tilt} sign {sign}: {} samples to {last:?}",
                    samples.len()
                );
                for w in samples.windows(3) {
                    let (p, q) = (w[1].point - w[0].point, w[2].point - w[1].point);
                    assert!(
                        p.dot(&q) > 0.0,
                        "tilt {tilt}: turned back at {:?}",
                        w[1].point
                    );
                }
            }
        }
    }
}

#[test]
fn a_trace_ending_in_a_crossing_loses_the_step_past_it() {
    use super::{MarchSample, drop_overshoot};
    let at = |x: f64| MarchSample {
        u1: x,
        v1: 0.0,
        u2: x,
        v2: 0.0,
        point: crate::geometry::Point3::new(x, 0.0, 0.0),
    };
    let mut past = vec![at(0.0), at(1.0), at(2.1)];
    drop_overshoot(&mut past, &at(2.0));
    assert_eq!(past.len(), 2, "the step past the crossing goes");
    let mut short = vec![at(0.0), at(1.0), at(1.9)];
    drop_overshoot(&mut short, &at(2.0));
    assert_eq!(short.len(), 3, "a step short of it stays");
}
