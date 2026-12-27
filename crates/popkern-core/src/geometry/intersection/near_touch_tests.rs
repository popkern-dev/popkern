//! Two simple surfaces placed all but touching, the gap between them known:
//! how many curves pass the place, and which way they run.
//!
//! Over the plane both lie nearly in, the gap is `g + ½ (λ₁x² + λ₂y²)`,
//! `λ` the difference of their bends. Its sign says what is there: nothing,
//! one small loop, or two arms either side.

use super::super::pair_oracle::{Draw, Window};
use super::*;
use crate::attempt::with_forced_decline;
use crate::geometry::CurveEval;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::surface_surface_typed::{
    ContactSearchPolicy, TypedIntersectionOptions, intersect_surfaces_typed_with,
};
use crate::geometry::{Point3, Vec3};
use crate::geometry::{surface::SurfaceEval, surface_kind::SurfaceKind};
use std::f64::consts::{PI, TAU};

#[path = "near_touch_parts_tests.rs"]
mod parts;
use parts::{joined, parts_near};

const ALL_ROUND: (f64, f64) = (0.0, TAU);
const BUT_THE_MARCH: &[(&str, &str)] = &[
    ("surface pair", "plane section"),
    ("surface pair", "rulings of two cylinders"),
    ("surface pair", "circles about one axis"),
    ("surface pair", "lines through one tip"),
    ("surface pair", "swept lines"),
    ("surface pair", "swept circles"),
];
const CURVED: [SurfaceKind; 4] = [
    SurfaceKind::Cylinder,
    SurfaceKind::Cone,
    SurfaceKind::Sphere,
    SurfaceKind::Torus,
];

/// A motion: turned about the origin, then moved.
struct Motion {
    turned: [Vec3; 3],
    moved: Vec3,
}

impl Motion {
    fn vector(&self, v: Vec3) -> Vec3 {
        self.turned[0] * v.x + self.turned[1] * v.y + self.turned[2] * v.z
    }

    fn point(&self, p: Point3) -> Point3 {
        Point3::new(0.0, 0.0, 0.0) + self.vector(p - Point3::new(0.0, 0.0, 0.0)) + self.moved
    }

    /// Takes `q` to `p`, the frame `from` to the frame `to`.
    fn between((q, from): (Point3, [Vec3; 3]), (p, to): (Point3, [Vec3; 3])) -> Self {
        let unit = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let turned = unit
            .map(|e| to[0] * from[0].dot(&e) + to[1] * from[1].dot(&e) + to[2] * from[2].dot(&e));
        let mut motion = Self {
            turned,
            moved: Vec3::new(0.0, 0.0, 0.0),
        };
        motion.moved = p - motion.point(q);
        motion
    }

    fn surface(&self, s: &SurfaceGeometry) -> SurfaceGeometry {
        let unit = |v: Vec3| self.vector(v).normalized().expect("an axis");
        match s {
            SurfaceGeometry::Plane { origin, normal, .. } => {
                let normal = unit(*normal);
                let (u_axis, v_axis) = orthonormal_basis(normal);
                SurfaceGeometry::Plane {
                    origin: self.point(*origin),
                    normal,
                    u_axis,
                    v_axis,
                }
            }
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            } => SurfaceGeometry::Cylinder {
                origin: self.point(*origin),
                axis: unit(*axis),
                radius: *radius,
            },
            SurfaceGeometry::Cone {
                apex,
                axis,
                half_angle,
            } => SurfaceGeometry::Cone {
                apex: self.point(*apex),
                axis: unit(*axis),
                half_angle: *half_angle,
            },
            SurfaceGeometry::Sphere {
                center,
                radius,
                axis,
            } => SurfaceGeometry::Sphere {
                center: self.point(*center),
                radius: *radius,
                axis: unit(*axis),
            },
            SurfaceGeometry::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            } => SurfaceGeometry::Torus {
                center: self.point(*center),
                axis: unit(*axis),
                major_radius: *major_radius,
                minor_radius: *minor_radius,
            },
            SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => panic!("simple surfaces only"),
        }
    }
}

/// A surface drawn at random, its window, and a place on it.
fn placed(kind: SurfaceKind, draw: &mut Draw) -> (SurfaceGeometry, Window, (f64, f64)) {
    let axis = draw.direction();
    let p = draw.point(0.3);
    let round = draw.between(0.0, TAU);
    let origin = Point3::new(p.x, p.y, p.z);
    match kind {
        SurfaceKind::Plane => {
            let (u_axis, v_axis) = orthonormal_basis(axis);
            let plane = SurfaceGeometry::Plane {
                origin,
                normal: axis,
                u_axis,
                v_axis,
            };
            (plane, ((-3.0, 3.0), (-3.0, 3.0)), (0.1, -0.2))
        }
        SurfaceKind::Cylinder => {
            let radius = draw.between(0.2, 1.2);
            let rod = SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            };
            (
                rod,
                (ALL_ROUND, (-3.0, 3.0)),
                (round, draw.between(-1.0, 1.0)),
            )
        }
        SurfaceKind::Cone => {
            let cone = SurfaceGeometry::Cone {
                apex: origin,
                axis,
                half_angle: draw.between(0.2, 1.0),
            };
            (
                cone,
                (ALL_ROUND, (0.05, 2.5)),
                (round, draw.between(0.5, 1.5)),
            )
        }
        SurfaceKind::Sphere => {
            let ball = SurfaceGeometry::Sphere {
                center: origin,
                radius: draw.between(0.3, 1.5),
                axis,
            };
            (
                ball,
                (ALL_ROUND, (0.0, PI)),
                (round, draw.between(0.4, 2.7)),
            )
        }
        SurfaceKind::Torus
        | SurfaceKind::Nurbs
        | SurfaceKind::Gregory
        | SurfaceKind::PolyhedralSpline => {
            let minor_radius = draw.between(0.1, 0.5);
            let ring = SurfaceGeometry::Torus {
                center: origin,
                axis,
                major_radius: minor_radius + draw.between(0.1, 1.0),
                minor_radius,
            };
            (
                ring,
                (ALL_ROUND, ALL_ROUND),
                (round, draw.between(0.0, TAU)),
            )
        }
    }
}

/// How `s` bends at `uv` in the plane of `x` and `y`, by `xx`, `xy`, `yy`,
/// its height read along `n`.
fn bends(s: &SurfaceGeometry, (u, v): (f64, f64), [x, y, n]: [Vec3; 3]) -> [f64; 3] {
    let (su, sv) = s.first_partials(u, v);
    let [uu, uv, vv] = [
        s.second_partial_uu(u, v).dot(&n),
        s.second_partial_uv(u, v).dot(&n),
        s.second_partial_vv(u, v).dot(&n),
    ];
    let (e, f, g) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
    let det = e * g - f * f;
    let chart = |d: Vec3| {
        let (a, b) = (d.dot(&su), d.dot(&sv));
        ((g * a - f * b) / det, (e * b - f * a) / det)
    };
    let (cx, cy) = (chart(x), chart(y));
    let form = |a: (f64, f64), b: (f64, f64)| {
        uu * a.0 * b.0 + uv * (a.0 * b.1 + a.1 * b.0) + vv * a.1 * b.1
    };
    [form(cx, cx), form(cx, cy), form(cy, cy)]
}

/// A placement and what is known of it.
struct Near {
    a: (SurfaceGeometry, Window),
    b: (SurfaceGeometry, Window),
    at: Point3,
    /// The gap's bends, the lesser first, and the direction of each.
    bends: [(f64, Vec3); 2],
}

/// `second` laid against `first` at a place of each, `gap` along the first's
/// normal; `None` where they bend all but alike.
fn near(first: SurfaceKind, second: SurfaceKind, gap: f64, draw: &mut Draw) -> Option<Near> {
    let (a, wa, uva) = placed(first, draw);
    let (b, wb, uvb) = placed(second, draw);
    let frame = |s: &SurfaceGeometry, (u, v): (f64, f64), spin: f64, side: f64| {
        let n = s.normal_at(u, v).normalized().expect("a normal") * side;
        let (x, y) = orthonormal_basis(n);
        let x = x * spin.cos() + y * spin.sin();
        [x, n.cross(&x), n]
    };
    let side = if draw.between(0.0, 1.0) < 0.5 {
        1.0
    } else {
        -1.0
    };
    let on = frame(&a, uva, 0.0, 1.0);
    let from = frame(&b, uvb, draw.between(0.0, TAU), side);
    let p = a.point_at(uva.0, uva.1);
    let motion = Motion::between((b.point_at(uvb.0, uvb.1), from), (p + on[2] * gap, on));
    let moved = motion.surface(&b);
    let foot = moved.closest_point(&(p + on[2] * gap))?;
    let (ba, bb) = (bends(&a, uva, on), bends(&moved, foot, on));
    let [xx, xy, yy] = [bb[0] - ba[0], bb[1] - ba[1], bb[2] - ba[2]];
    let (mean, half) = (0.5 * (xx + yy), 0.5 * (xx - yy));
    let size = half.hypot(xy);
    let turn = 0.5 * xy.atan2(half);
    let along = on[0] * turn.cos() + on[1] * turn.sin();
    let across = on[1] * turn.cos() - on[0] * turn.sin();
    let bends = [(mean - size, across), (mean + size, along)];
    let least = bends[0].0.abs().min(bends[1].0.abs());
    (least > 0.3).then_some(Near {
        a: (a, wa),
        b: (moved, wb),
        at: p,
        bends,
    })
}

/// What is wrong with the curves found at a near touch, if anything.
fn wrong(near: &Near, gap: f64, found: &[SurfaceSurfaceIntersection]) -> Option<String> {
    let least = near.bends[0].0.abs().min(near.bends[1].0.abs());
    let width = |bend: f64| (2.0 * gap.abs() / bend.abs()).sqrt();
    let reach = 3.0 * width(least);
    let mut parts = Vec::new();
    for i in found {
        if let SurfaceSurfaceIntersection::Curve(c) = i {
            use crate::geometry::curve_account::CurveCertainty as C;
            match c.account.certainty {
                C::Exact => {}
                C::Certified { within } if within <= 0.5e-8 => {}
                // Between surfaces that far apart no curve is nearer both.
                C::Marched { error } | C::Fitted { error }
                    if gap.abs() < 1.0e-8 && error <= 1.0e-8 => {}
                C::Certified { .. } | C::Marched { .. } | C::Fitted { .. } => {
                    let why =
                        crate::geometry::certify::bound_curve(c, (&near.a.0, &near.b.0), 0.5e-8);
                    return Some(format!("not proved: {:?} {why:?}", c.account));
                }
            }
        }
        let SurfaceSurfaceIntersection::Curve(c) = i else {
            return Some("one place".into());
        };
        parts.extend(parts_near(c, near.at, reach));
    }
    if gap.abs() < 1.0e-8 {
        return not_a_touch(near, &parts, reach);
    }
    let parts = joined(parts);
    let [(low, across), (high, along)] = near.bends;
    let closed = |p: &[Point3]| p[0].distance_to(&p[p.len() - 1]) < 3.0e-8;
    if low * high > 0.0 {
        // One loop where the gap and its bends differ in sign.
        let loops = usize::from(gap * low < 0.0);
        if parts.len() != loops {
            return Some(format!("{} curves for {loops} loop", parts.len()));
        }
        return parts
            .iter()
            .any(|p| !closed(p))
            .then(|| "a loop left open".into());
    }
    if parts.len() != 2 {
        return Some(format!("{} curves for two arms", parts.len()));
    }
    // The arms cross the direction whose bend differs in sign from the gap.
    let (bend, d) = if gap * low < 0.0 {
        (low, across)
    } else {
        (high, along)
    };
    let mut sides = [false; 2];
    for part in &parts {
        let nearest = part
            .iter()
            .min_by(|p, q| p.distance_to(&near.at).total_cmp(&q.distance_to(&near.at)))?;
        let way = (*nearest - near.at).dot(&d);
        if (way.abs() / width(bend) - 1.0).abs() > 0.2 {
            return Some(format!(
                "an arm {way:e} from the touch, not {:e}",
                width(bend)
            ));
        }
        sides[usize::from(way > 0.0)] = true;
    }
    (sides != [true; 2]).then(|| "both arms on one side".into())
}

/// Surfaces within the resolution of each other are one place there: nothing
/// but the place, or two curves crossing in it.
fn not_a_touch(near: &Near, parts: &[Vec<Point3>], reach: f64) -> Option<String> {
    let [(low, _), (high, _)] = near.bends;
    let on = |p: &Point3| p.distance_to(&near.at) < 1.5e-8;
    let ends = parts.iter().flat_map(|p| [p[0], p[p.len() - 1]]);
    let out = ends
        .filter(|p| p.distance_to(&near.at) > 0.9 * reach)
        .count();
    let arms = if low * high > 0.0 { 0 } else { 4 };
    if out != arms || (arms == 0 && !parts.is_empty()) {
        return Some(format!("{out} arms for {arms}, in {} parts", parts.len()));
    }
    let past = parts.iter().filter(|p| !p.iter().any(on)).count();
    (past > 0).then(|| format!("{past} of {} parts pass the place by", parts.len()))
}

/// Solved as a boolean asks.
fn solve(near: &Near) -> Vec<SurfaceSurfaceIntersection> {
    let ((a, wa), (b, wb)) = (&near.a, &near.b);
    let options = TypedIntersectionOptions {
        seeds: &[],
        extent: 1.0,
        contacts: ContactSearchPolicy::Always,
    };
    let found = intersect_surfaces_typed_with((a, *wa), (b, *wb), &Tolerance::default(), options);
    found.expect("solved").curves.intersections
}

/// Gaps in resolutions: past it, and within it.
const RESOLVED: (f64, f64) = (1.5, 100.0);
const WITHIN: (f64, f64) = (0.1, 0.95);

/// Placements of every pair at gaps between two sizes either side: what each
/// finds wrong.
fn survey(
    each: usize,
    (least, most): (f64, f64),
    answer: impl Fn(&Near) -> Vec<SurfaceSurfaceIntersection>,
) -> Vec<String> {
    let mut out = Vec::new();
    let mut draw = Draw::new(31);
    let mut kinds = vec![SurfaceKind::Plane];
    kinds.extend(CURVED);
    for (i, &first) in kinds.iter().enumerate() {
        for &second in &kinds[i.max(1)..] {
            let mut done = 0;
            while done < each {
                let size = 1.0e-8 * least * (most / least).powf(draw.between(0.0, 1.0));
                let gap = if draw.between(0.0, 1.0) < 0.5 {
                    size
                } else {
                    -size
                };
                let Some(near) = near(first, second, gap, &mut draw) else {
                    if first == SurfaceKind::Plane
                        && second != SurfaceKind::Sphere
                        && second != SurfaceKind::Torus
                    {
                        break; // A ruling lies flat on a plane.
                    }
                    continue;
                };
                if let Some(what) = wrong(&near, gap, &answer(&near)) {
                    out.push(format!(
                        "{first:?} {second:?} {done}: gap {gap:e} bends {:?}: {what}",
                        near.bends.map(|b| b.0)
                    ));
                }
                done += 1;
            }
        }
    }
    out
}

#[test]
fn two_simple_surfaces_all_but_touching_meet_in_the_curves_there_are() {
    let faults = survey(40, RESOLVED, solve);
    assert!(faults.is_empty(), "{}\n{}", faults.len(), faults.join("\n"));
}

#[test]
fn the_march_finds_the_curves_of_a_near_touch() {
    let faults = survey(12, RESOLVED, |near| {
        with_forced_decline(BUT_THE_MARCH, || solve(near))
    });
    assert!(faults.is_empty(), "{}\n{}", faults.len(), faults.join("\n"));
}

/// Within the resolution there is nothing to resolve: the surfaces touch, or
/// cross where they touch.
#[test]
fn two_simple_surfaces_within_the_resolution_of_touching_touch() {
    let faults = survey(12, WITHIN, solve);
    assert!(faults.is_empty(), "{}\n{}", faults.len(), faults.join("\n"));
}

#[test]
fn the_march_finds_a_touch_within_the_resolution() {
    let faults = survey(6, WITHIN, |near| {
        with_forced_decline(BUT_THE_MARCH, || solve(near))
    });
    assert!(faults.is_empty(), "{}\n{}", faults.len(), faults.join("\n"));
}
