//! Touches at and beside a chart's pole, where the face chart is polar
//! about a point that is not the touch (PK-1428).

use super::*;
use crate::geometry::Vec3;
use crate::geometry::intersection::contact_classify::{ContactSide, SurfaceContactKind};
use crate::geometry::nurbs_surface::NurbsSurface;

const SCALE: ContactScale = ContactScale {
    linear: 1e-8,
    extent: 2.0,
};

/// The rational ball net of radius `r` scaled by `s` along its axes, each
/// control point sent through `place`.
fn ellipsoid(r: f64, s: [f64; 3], place: impl Fn(Vec3) -> Point3) -> SurfaceGeometry {
    let w = 0.5_f64.sqrt();
    let ring = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let meridian = [(0.0, -r), (r, -r), (r, 0.0), (r, r), (0.0, r)];
    let (mut control_points, mut weights) = (Vec::new(), Vec::new());
    for (i, (x, y)) in ring.into_iter().enumerate() {
        for (j, (rho, z)) in meridian.into_iter().enumerate() {
            control_points.push(place(Vec3::new(s[0] * rho * x, s[1] * rho * y, s[2] * z)));
            weights.push([1.0, w][i % 2] * [1.0, w][j % 2]);
        }
    }
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        knots_v: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        control_points,
        num_u: 9,
        num_v: 5,
        weights,
    })
}

/// The rotation taking the unit `a` to the unit `b` (not opposite).
fn turn(a: Vec3, b: Vec3) -> impl Fn(Vec3) -> Vec3 {
    let (axis, c) = (a.cross(&b), a.dot(&b));
    move |x| x * c + axis.cross(&x) + axis * (axis.dot(&x) / (1.0 + c))
}

/// The exact outward normal at `p` of the ball net about the origin with
/// axes proportional to `s`.
fn outward(s: [f64; 3], p: Point3) -> Vec3 {
    let n = Vec3::new(
        p.x / (s[0] * s[0]),
        p.y / (s[1] * s[1]),
        p.z / (s[2] * s[2]),
    );
    n.normalized().unwrap()
}

/// A ball touching another `off` (of the chart's range) from its pole,
/// from inside and outside, is found at the touch and typed, in either
/// order. The recorded failing state: from the
/// face chart alone nine of the 84 were missed (1e-6 and 1e-7 from the
/// pole) or read as crossings (5e-9), and a difference was served as if
/// its bodies stood apart.
#[test]
fn a_touch_beside_a_ball_s_pole_is_found_and_typed() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut wrong = Vec::new();
    for shape in [[1.0, 1.0, 0.85], [1.0, 1.15, 0.95], [1.0, 1.3, 1.05]] {
        let big = ellipsoid(1.1, shape, |x| origin + x);
        let small = ellipsoid(0.36, [1.0, 1.1, 0.9], |x| origin + x);
        for off in [0.0, 5e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-3] {
            for (inside, foot) in [(true, (0.37, 0.61)), (false, (0.81, 0.3))] {
                let uv = (0.137, 1.0 - off);
                let p = big.point_at(uv.0, uv.1);
                let n = outward(shape, p);
                let q = small.point_at(foot.0, foot.1);
                let m = outward([1.0, 1.1, 0.9], q);
                let spin = turn(m, if inside { n } else { n * -1.0 });
                let placed = ellipsoid(0.36, [1.0, 1.1, 0.9], |x| p + spin(x - (q - origin)));
                let whole = ((0.0, 1.0), (0.0, 1.0));
                for (order, a, b) in [("ab", &big, &placed), ("ba", &placed, &big)] {
                    let found = find_surface_contacts(a, whole, b, whole, SCALE);
                    let ok = matches!(&found.contacts[..], [c]
                        if c.point.distance_to(&p) <= 2e-9
                            && matches!(c.classification.kind,
                                SurfaceContactKind::TangentPoint { .. }));
                    if !ok {
                        let read: Vec<_> = found
                            .contacts
                            .iter()
                            .map(|c| {
                                (
                                    c.point.distance_to(&p),
                                    c.gap,
                                    c.classification.kind.clone(),
                                )
                            })
                            .collect();
                        let near: Vec<_> = found
                            .near_misses
                            .iter()
                            .chain(&found.deep_extrema)
                            .map(|m| (m.point.distance_to(&p), m.gap))
                            .collect();
                        wrong.push(format!(
                            "{shape:?} {off:e} {inside} {order}: {read:?} | {near:?}"
                        ));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A plane, a cylinder and a cone a ball touches beside its pole: each
/// touch found and typed. Recorded failing state: the classifier read the
/// ball's normal in its own chart, 1e-8 off at 1e-8 from the pole, and
/// refused the cone's touch as one of surfaces not parallel.
#[test]
fn a_ball_s_touch_beside_its_pole_on_an_analytic_surface_is_found() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let shape = [1.0, 1.15, 0.95];
    let scale = ContactScale {
        linear: 1e-8,
        extent: 5.0,
    };
    let whole = ((0.0, 1.0), (0.0, 1.0));
    let mut wrong = Vec::new();
    // Off the origin, where the chart's rounding is what a part's is.
    let away = Vec3::new(2.1, -1.7, 3.3);
    let ball = ellipsoid(0.4, shape, |x| origin + away + x);
    for off in [0.0, 5e-9, 1e-8, 1e-7, 1e-6, 1e-5] {
        let p = ball.point_at(0.137, off);
        let n = outward(shape, p - away);
        let along = n.cross(&Vec3::new(1.0, 0.3, 0.0)).normalized().unwrap();
        let half: f64 = 0.3;
        let others = [
            (
                "plane",
                SurfaceGeometry::Plane {
                    origin: p + along * 0.3,
                    normal: n,
                    u_axis: along,
                    v_axis: n.cross(&along),
                },
                ((-1.0, 1.0), (-1.0, 1.0)),
            ),
            (
                "cylinder",
                SurfaceGeometry::Cylinder {
                    origin: p - n * 1.5 - along * 1.1,
                    axis: along,
                    radius: 1.5,
                },
                ((0.0, std::f64::consts::TAU), (0.2, 3.0)),
            ),
            (
                "cone",
                SurfaceGeometry::Cone {
                    apex: p - along * 3.0,
                    axis: along * half.cos() - n * half.sin(),
                    half_angle: half,
                },
                ((0.0, std::f64::consts::TAU), (0.6, 4.2)),
            ),
        ];
        for (name, other, window) in &others {
            for swapped in [false, true] {
                let found = if swapped {
                    find_surface_contacts(other, *window, &ball, whole, scale)
                } else {
                    find_surface_contacts(&ball, whole, other, *window, scale)
                };
                // On it, or on the pole that can't be told from it.
                let pole = ball.point_at(0.0, 0.0);
                let placed = |at: &Point3| {
                    let near = |q: &Point3, within: f64| at.distance_to(q) <= within;
                    near(&p, 2e-9) || near(&p, scale.linear) && near(&pole, 1e-15)
                };
                let ok = matches!(&found.contacts[..], [c]
                    if placed(&c.point)
                        && matches!(c.classification.kind,
                            SurfaceContactKind::TangentPoint { .. }));
                if !ok {
                    let read: Vec<_> = found
                        .contacts
                        .iter()
                        .map(|c| (c.point.distance_to(&p), c.classification.kind.clone()))
                        .collect();
                    wrong.push(format!("{name} {off:e} swapped {swapped}: {read:?}"));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A ball crossing a torus at its pole, bent more than the ball one way
/// round and less the other, is typed a crossing and placed at the pole
/// from wherever a trace asks, the torus a rounding or two off it. Recorded
/// failing state: measured along the pole's normal the ball's curvature
/// beside it read half its own and the crossing a touch (SR-V 13049); the
/// contact stood beside the pole, a node off the ball's vertex.
#[test]
fn a_crossing_at_a_ball_s_pole_is_typed_and_placed_there() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let ball = ellipsoid(1.0, [1.0, 1.0, 1.0], |x| origin + x);
    let scale = ContactScale {
        linear: 1e-8,
        extent: 2.0,
    };
    for shift in [0.0, 1e-11] {
        let torus = SurfaceGeometry::Torus {
            center: Point3::new(shift, 0.0, -0.5),
            axis: Vec3::new(0.0, 1.0, 0.0),
            major_radius: 0.7,
            minor_radius: 0.8,
        };
        let whole = ((0.0, 1.0), (0.0, 1.0));
        let turn = std::f64::consts::TAU;
        let window = ((0.0, turn), (0.0, turn));
        for off in [1e-7, 3e-4, 0.01] {
            let seed = (0.137, 1.0 - off);
            let c = contact_from((&ball, whole), (&torus, window), seed, 0.01, scale)
                .unwrap_or_else(|| panic!("no contact from {off:e}"));
            assert!(
                matches!(
                    c.classification.kind,
                    SurfaceContactKind::CrossingPoint { .. }
                ),
                "{off:e}: {:?}",
                c.classification.kind
            );
            assert_eq!(c.uv1.1, 1.0, "shift {shift:e} from {off:e}");
        }
    }
}

/// A trace reaches a pole on the meridian it came along, and any other
/// place at the place's own parameters.
#[test]
fn a_pole_is_reached_on_the_meridian_travelled() {
    use crate::geometry::chart::jacobian::reached_from;
    let origin = Point3::new(0.0, 0.0, 0.0);
    let ball = ellipsoid(1.0, [1.0, 1.2, 0.9], |x| origin + x);
    assert_eq!(reached_from(&ball, (0.0, 1.0), (0.3, 0.99)), (0.3, 1.0));
    assert_eq!(reached_from(&ball, (0.2, 0.98), (0.3, 0.97)), (0.2, 0.98));
}

/// A rod resting on a ball a hair from its pole touches it there, from
/// wherever a trace asks and however wide the faces: the pole stands for the
/// contact only where the two are parallel at it. Recorded failing state: at
/// 1e-7 off, moved onto the pole, their normals 3e-7 apart were refused over
/// faces a metre wide, and there was no contact at all (corpus BL-E 7364).
#[test]
fn a_touch_a_hair_from_a_pole_is_a_touch() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let ball = ellipsoid(1.0, [1.0, 1.0, 1.0], |x| origin + x);
    let whole = ((0.0, 1.0), (0.0, 1.0));
    let along = ((0.0, std::f64::consts::TAU), (0.0, 4.0));
    for hair in [0.0, 1e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5] {
        let rod = SurfaceGeometry::Cylinder {
            origin: Point3::new(1.25 * hair, -2.0, 1.25),
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: 0.25,
        };
        for extent in [1e-3, 0.1, 1.0] {
            let scale = ContactScale {
                linear: 1e-8,
                extent,
            };
            let from = |seed| contact_from((&ball, whole), (&rod, along), seed, 1e-6, scale);
            for seed in [(0.137, 1.0 - 1e-5), (0.62, 1.0 - 1e-4)] {
                let c = from(seed).unwrap_or_else(|| panic!("{hair:e} {extent}: no contact"));
                assert!(
                    c.classification.kind.is_touch(),
                    "{hair:e} {extent}: {:?}",
                    c.classification.kind
                );
                let at = Point3::new(hair, 0.0, 1.0);
                let on_pole = c.uv1.1 == 1.0 && hair <= 1e-6;
                let there = c.point.distance_to(&at) < 2e-8;
                assert!(there || on_pole, "{hair:e} {extent}: {:?}", c.point);
            }
        }
    }
}

/// The search places a contact where a trace that runs into it ends: on a
/// ball's pole it can't be told apart from, whichever surface is asked first.
/// Recorded failing state: the search left it where the normals are parallel,
/// up to 1e-7 beside the pole the arms ended on (corpus ST-V 8874).
#[test]
fn the_search_and_a_trace_place_a_contact_alike() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let ball = ellipsoid(1.0, [1.0, 1.0, 1.0], |x| origin + x);
    let whole = ((0.0, 1.0), (0.0, 1.0));
    let along = ((0.0, std::f64::consts::TAU), (0.0, 4.0));
    let scale = ContactScale {
        linear: 1e-8,
        extent: 1.0,
    };
    for hair in [0.0, 1e-9, 3e-8, 1e-7, 1e-5] {
        // The ball inside a wall four times as round.
        let wall = SurfaceGeometry::Cylinder {
            origin: Point3::new(-3.0 * hair, -2.0, -3.0),
            axis: Vec3::new(0.0, 1.0, 0.0),
            radius: 4.0,
        };
        let seed = (0.137, 1.0 - 1e-5);
        let traced = contact_from((&ball, whole), (&wall, along), seed, 1e-6, scale);
        let traced = traced.expect("a contact").point;
        let pair = [
            find_surface_contacts(&ball, whole, &wall, along, scale),
            find_surface_contacts(&wall, along, &ball, whole, scale),
        ];
        for found in pair {
            let nearest = found.contacts.iter().map(|c| c.point.distance_to(&traced));
            let nearest = nearest.fold(f64::INFINITY, f64::min);
            assert!(nearest < 5e-10, "{hair:e}: {nearest:e} from {traced:?}");
        }
    }
}

/// The normal at a ball's pole is the one beside it, whatever sign rounding
/// gives the vanished product of its partials there: a small ball resting on
/// its pole inside a large one lies inside it, whichever is asked first.
/// Recorded failing state: with the small ball first the touch read on the
/// other side at some of these turns, and the difference was declined (corpus
/// BB-I 16157).
#[test]
fn a_ball_resting_on_its_pole_inside_another_is_inside_it() {
    use popkern_math::PortableMath;
    for k in 0..24 {
        let a = 0.3 + 0.37 * k as f64;
        let way = Vec3::new(a.pcos() * (1.7 * a).psin(), a.psin(), a.pcos());
        let way = way.normalized().expect("a direction");
        let lay = turn(Vec3::Z, way);
        let centre = Point3::new(-1.1, 0.4 + 0.1 * k as f64, -2.3);
        let large = SurfaceGeometry::Sphere {
            center: centre,
            radius: 1.0,
            axis: way
                .cross(&Vec3::new(1.0, 0.0, 0.0))
                .normalized()
                .expect("an axis"),
        };
        let small = ellipsoid(0.35, [1.0; 3], |p| centre + way * 0.65 + lay(p));
        let window = |s: &SurfaceGeometry| s.parameter_range();
        for (first, second) in [(&small, &large), (&large, &small)] {
            let found = find_surface_contacts(first, window(first), second, window(second), SCALE);
            let [c] = &found.contacts[..] else {
                panic!("one touch at turn {k}: {found:?}")
            };
            let out = |s: &SurfaceGeometry, uv: (f64, f64), centre: Point3| {
                let n = s.normal_at(uv.0, 0.5);
                n.dot(&(s.point_at(uv.0, 0.5) - centre)) > 0.0
            };
            let (own, other) = if std::ptr::eq(first, &small) {
                (centre + way * 0.65, false)
            } else {
                (centre, true)
            };
            // The large ball is outside the small one, the small inside the large.
            let along = out(first, c.uv1, own) != other;
            let side = if along {
                ContactSide::AlongNormal
            } else {
                ContactSide::AgainstNormal
            };
            assert_eq!(
                c.classification.kind,
                SurfaceContactKind::TangentPoint { side },
                "turn {k}"
            );
        }
    }
}
