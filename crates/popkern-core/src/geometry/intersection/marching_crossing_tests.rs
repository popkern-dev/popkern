use super::Crossing;
use crate::attempt::with_forced_decline;
use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::marching::marching_rules::Holds;
use crate::geometry::intersection::marching::{MarchEnd, MarchSample, seed_on_curve};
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
    // The march's own answer: the sweep of the rod's lines comes first.
    let march = || intersect_surfaces(a.0, a.1.0, a.1.1, b.0, b.1.0, b.1.1, &tol);
    let result = with_forced_decline(&[("surface pair", "swept lines")], march)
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
    use crate::geometry::intersection::marching::march_one_direction;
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
                    sign,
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

/// A ball resting in a round wall, `depth` past touching: the surfaces
/// meet in a loop too shallow to tell from a point.
/// `axis` is the ball's: along x, the touch is at its pole.
fn resting(depth: f64, axis: Vec3) -> (SurfaceGeometry, SurfaceGeometry) {
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.5 + depth, 0.0, 0.0),
        radius: 1.0,
        axis,
    };
    let wall = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, -2.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.5,
    };
    (ball, wall)
}

/// Everywhere in the zone of a touch the surfaces cross too gently to rule it
/// out, on its pole's side and off it, and on a curve that is no touch they
/// don't.
#[test]
fn a_touch_is_ruled_out_only_where_the_surfaces_cross_too_steeply() {
    use super::super::marching_crossing_contact::clear_of_touches;
    use super::MarchSample;
    use crate::geometry::surface::SurfaceEval;
    use crate::geometry::uv_projection::project_point_to_uv;
    let clear = |depth: f64, axis: Vec3, (out, turn): (f64, f64)| {
        let (ball, wall) = resting(depth, axis);
        let beside = Point3::new(1.5, out * turn.cos(), out * turn.sin());
        let (u2, v2) = project_point_to_uv(&wall, &beside).unwrap();
        let (u1, v1) = project_point_to_uv(&ball, &wall.point_at(u2, v2)).unwrap();
        let sample = MarchSample {
            u1,
            v1,
            u2,
            v2,
            point: ball.point_at(u1, v1),
        };
        clear_of_touches((&ball, &wall), &sample, 1.0, &Tolerance::default())
    };
    let axes = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)];
    for turn in (0..12).map(|k| f64::from(k) * 0.55) {
        for axis in axes {
            // The gap is a third of the square of the way out across the
            // wall's axis, and half of it along it.
            for out in [1e-7, 1e-6, 1e-5, 1e-4, 1.7e-4] {
                for depth in [0.0, 5e-9, 9e-9] {
                    assert!(!clear(depth, axis, (out, turn)), "{out:e} out, {turn}");
                }
            }
            // The loop of a ball a thousandth deep, near enough.
            let (c, s) = (turn.cos(), turn.sin());
            let loop_at = (2e-3 / (c * c / 3.0 + s * s)).sqrt();
            assert!(clear(1e-3, axis, (loop_at, turn)), "{loop_at} at {turn}");
        }
    }
}

/// How many samples a march beside the touch of `resting` takes,
/// from `off` out along the wall.
fn traced(depth: f64, off: f64, axis: Vec3) -> usize {
    use crate::geometry::intersection::degeneracy::RobustDegeneracyHandler;
    use crate::geometry::intersection::marching::{MarchSample, march};
    use crate::geometry::surface::SurfaceEval;
    use crate::geometry::uv_projection::project_point_to_uv;
    let (ball, wall) = resting(depth, axis);
    let beside = Point3::new(1.5, off, 0.3 * off);
    let (u1, v1) = project_point_to_uv(&ball, &beside).unwrap();
    let (u2, v2) = project_point_to_uv(&wall, &beside).unwrap();
    let start = MarchSample {
        u1,
        v1,
        u2,
        v2,
        point: ball.point_at(u1, v1),
    };
    let round = (-1.0, std::f64::consts::TAU - 1.0);
    let (samples, _) = march(
        &ball,
        round,
        // The analytic ball's own v runs from pole to pole.
        ball.parameter_range().1,
        &wall,
        round,
        (0.0, 4.0),
        &start,
        &Tolerance::default(),
        &RobustDegeneracyHandler,
    );
    samples.len()
}

/// A loop no deeper than the tolerance is a touch: the march finds a point
/// there, wherever it starts, and no curve. Recorded failing state: 30 to
/// 63 samples round it, as many as the steps allowed where the loop was
/// smaller than a step (225,000 in WT-I 1808); at the ball's pole, two or
/// three samples served as a curve (BB-I 7271). A deeper one is traced.
#[test]
fn a_march_round_a_touch_finds_a_point() {
    for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)] {
        for off in [1e-5, 5e-5, 2e-4] {
            for depth in [0.0, 2e-9, 5e-9, 9e-9] {
                let samples = traced(depth, off, axis);
                assert_eq!(samples, 1, "depth {depth:e} from {off:e}, {axis:?}");
            }
            let deep = traced(2e-8, off, axis);
            assert!(
                deep > 12,
                "two tolerances deep from {off:e}, {axis:?}: {deep}"
            );
        }
    }
}

/// A loop round a ball's pole is found from anywhere within or beside it,
/// as one off the pole is. Recorded failing state: from half way out, and
/// anywhere under 1e-7 deep, a point (PK-1428).
#[test]
fn a_loop_round_a_pole_is_traced_from_beside_it() {
    for depth in [2e-8_f64, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3] {
        for part in [0.1, 0.5, 0.95, 1.2] {
            let off = part * (6.0 * depth).sqrt();
            let samples = traced(depth, off, Vec3::new(1.0, 0.0, 0.0));
            assert!(samples > 12, "{depth:e} deep, {part} out: {samples}");
        }
    }
}

/// A ball, and a cone a fiftieth narrower touching it from within at the
/// origin: they cross there at a shallow angle, and their four arms bend.
pub(in crate::geometry::intersection::marching) fn ball_and_cone()
-> (SurfaceGeometry, SurfaceGeometry) {
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, -1.0),
        axis: Vec3::new(1.0, 0.0, 0.0),
        radius: 1.0,
    };
    let lean = 0.5_f64;
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, -0.98 / lean.tan(), 0.0),
        axis: Vec3::new(0.0, lean.cos(), -lean.sin()),
        half_angle: lean,
    };
    (ball, cone)
}

/// The sample of both at `p`, near them.
pub(in crate::geometry::intersection::marching) fn sample_of(
    ball: &SurfaceGeometry,
    cone: &SurfaceGeometry,
    p: Point3,
) -> MarchSample {
    use crate::geometry::uv_projection::project_point_to_uv;
    let (u1, v1) = project_point_to_uv(ball, &p).expect("a foot");
    let (u2, v2) = project_point_to_uv(cone, &p).expect("a foot");
    MarchSample {
        u1,
        v1,
        u2,
        v2,
        point: p,
    }
}

/// The sample on an arm of theirs near `(x, y)`.
pub(in crate::geometry::intersection::marching) fn on_arm(
    ball: &SurfaceGeometry,
    cone: &SurfaceGeometry,
    (x, y): (f64, f64),
) -> MarchSample {
    let near = sample_of(ball, cone, Point3::new(x, y, -0.5 * (x * x + y * y)));
    seed_on_curve((ball, cone), &near, Holds::Crossing, &Tolerance::default()).expect("on the arm")
}

/// An arm brought to the crossing from thirty zones out stands on the curve
/// all the way. Recorded failing state: the chord there lies within the
/// tolerance of both and its points were taken as they were, up to 1e-4 beside
/// the arm (corpus SW-V 6477).
#[test]
fn an_arm_is_brought_to_its_crossing_along_its_own_bend() {
    let tol = Tolerance::default();
    let (ball, cone) = ball_and_cone();
    let at = sample_of(&ball, &cone, Point3::new(0.0, 0.0, 0.0));
    let zone = (2.0 * tol.linear() / 0.0204_f64).sqrt();
    let mut samples = vec![on_arm(&ball, &cone, (0.02, 0.0028))];
    let windows = windows_of(&ball, &cone);
    Crossing::new(windows.0, windows.1, &tol).approach(&mut samples, &at, zone, 0.004);
    assert!(samples.len() >= 4, "{} samples", samples.len());
    for s in &samples[1..] {
        let there = seed_on_curve((&ball, &cone), s, Holds::Crossing, &tol).expect("on the arm");
        let off = there.point.distance_to(&s.point);
        assert!(off < 1e-9, "{off:e} beside the arm at {:?}", s.point);
    }
}

/// Where the surfaces stand half a resolution apart at the crossing their
/// branches pass it by, and an arm leaves its branch to come in: straight,
/// within the resolution of both, never stepping aside. Recorded failing
/// state: followed to the zone and set on an older chord there, it turned by
/// 0.22 between two steps (corpus BG-V 17776: 14e-6 aside, twice over a seam).
#[test]
fn an_arm_comes_straight_in_where_its_branch_passes_the_crossing_by() {
    use crate::geometry::surface::SurfaceEval;
    let tol = Tolerance::default();
    let (_, cone) = ball_and_cone();
    let mut widest = 0.0_f64;
    for gap in [-5e-9, 5e-9] {
        let ball = SurfaceGeometry::Sphere {
            center: Point3::new(0.0, 0.0, gap - 1.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
        };
        let at = sample_of(&ball, &cone, Point3::new(0.0, 0.0, 0.0));
        let zone = (2.0 * tol.linear() / 0.0204_f64).sqrt();
        let mut samples = vec![on_arm(&ball, &cone, (0.02, 0.0028))];
        let windows = windows_of(&ball, &cone);
        Crossing::new(windows.0, windows.1, &tol).approach(&mut samples, &at, zone, 2e-4);
        samples.push(at);
        assert!(samples.len() > 50, "{} samples", samples.len());
        for s in &samples {
            let off = ball.point_at(s.u1, s.v1).distance_to(&s.point);
            let other = cone.point_at(s.u2, s.v2).distance_to(&s.point);
            assert!(off.max(other) <= tol.linear_reach(), "{off:e} {other:e}");
        }
        let ways: Vec<Vec3> = samples
            .windows(2)
            .filter_map(|w| (w[1].point - w[0].point).normalized())
            .collect();
        let turns = ways.windows(2).map(|w| w[0].cross(&w[1]).length());
        widest = widest.max(turns.fold(0.0, f64::max));
    }
    assert!(widest < 0.05, "it turns by {widest}");
}

/// A step from one arm over the crossing onto the arm across ends the trace
/// at the crossing, however much longer than the way there; one that stays on
/// its arm does not. Recorded failing state: past it the angle grew again,
/// nothing lay ahead, and the trace went on (corpus SR-V 14331).
#[test]
fn a_step_over_a_crossing_ends_at_it() {
    let tol = Tolerance::default();
    let (ball, cone) = ball_and_cone();
    let windows = windows_of(&ball, &cone);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let from = on_arm(&ball, &cone, (0.004, 0.00056));
    for (to, over) in [(-0.0125, true), (-0.02, true), (0.02, false)] {
        let reached = on_arm(&ball, &cone, (to, 0.14 * to));
        let way = (reached.point - from.point).normalized().expect("a way");
        let step = 0.25 * reached.point.distance_to(&from.point);
        let mut samples = vec![from.clone()];
        let end = Crossing::new(windows.0, windows.1, &tol).push(&mut samples, reached, way, step);
        assert_eq!(end == Some(MarchEnd::Node), over, "to {to}: {end:?}");
        if over {
            let last = samples.last().expect("a sample");
            assert!(last.point.distance_to(&origin) < 1e-8, "{:?}", last.point);
            assert!(samples.iter().all(|s| s.point.x >= -1e-8), "past it");
        }
    }
}

type Windowed<'a> = (&'a SurfaceGeometry, Window);

pub(in crate::geometry::intersection::marching) fn windows_of<'a>(
    ball: &'a SurfaceGeometry,
    cone: &'a SurfaceGeometry,
) -> (Windowed<'a>, Windowed<'a>) {
    let turn = std::f64::consts::TAU;
    (
        (ball, ((0.0, turn), (0.0, turn / 2.0))),
        (cone, ((0.0, turn), (0.0, 4.0))),
    )
}
