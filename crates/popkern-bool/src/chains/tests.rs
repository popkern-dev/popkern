//! Chains of real faces: a plate's top met by a rod's wall or a wall.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::{Chain, CutKind, Lying, PairTrims, Side, trimmed::trimmed};

/// The plate [0, 4] x [0, 4] x [-1, 0].
fn plate() -> BRep {
    block((0.0, 0.0, -1.0), (4.0, 4.0, 1.0))
}

fn block(at: (f64, f64, f64), size: (f64, f64, f64)) -> BRep {
    let corners = [(0.0, 0.0), (size.0, 0.0), (size.0, size.1), (0.0, size.1)]
        .map(|(x, y)| Point3::new(at.0 + x, at.1 + y, at.2));
    BRep::prism(&corners, Vec3::new(0.0, 0.0, 1.0), size.2).expect("block")
}

/// An upright rod about (x, y) through the plate.
fn rod(x: f64, y: f64, radius: f64) -> BRep {
    BRep::cylinder(radius, 4.0)
        .and_then(|r| r.transform(&Transform3::translation(x, y, -2.0)))
        .expect("rod")
}

fn face(brep: &BRep, wanted: impl Fn(&SurfaceGeometry) -> bool) -> FaceHandle {
    brep.faces
        .iter()
        .find(|(_, f)| f.surface.as_ref().is_some_and(|s| wanted(&s.geometry)))
        .map(|(h, _)| h)
        .expect("the face")
}

/// The flat face through `at`, square to `axis`.
fn flat(brep: &BRep, at: Point3, axis: Vec3) -> FaceHandle {
    face(brep, |s| match s {
        SurfaceGeometry::Plane { origin, normal, .. } => {
            normal.cross(&axis).length() < 1e-9 && (at - *origin).dot(normal).abs() < 1e-9
        }
        _ => false,
    })
}

fn top(plate: &BRep) -> FaceHandle {
    flat(plate, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
}

fn wall(rod: &BRep) -> FaceHandle {
    face(rod, |s| matches!(s, SurfaceGeometry::Cylinder { .. }))
}

/// The one curve two faces' surfaces meet in, read by `read`.
fn with_curve<T>(
    (a, fa): (&BRep, FaceHandle),
    (b, fb): (&BRep, FaceHandle),
    read: impl Fn(&CurveOnSurface, [Side<'_>; 2], &PairTrims, &Tolerance) -> T,
) -> T {
    let tolerance = Tolerance::default();
    let sides = [
        Side::of(a, fa).expect("a face"),
        Side::of(b, fb).expect("a face"),
    ];
    let wide = ((-20.0, 20.0), (-20.0, 20.0));
    let met = intersect_surfaces(
        sides[0].surface,
        wide.0,
        wide.1,
        sides[1].surface,
        wide.0,
        wide.1,
        &tolerance,
    )
    .expect("they meet");
    let curves: Vec<CurveOnSurface> = met
        .intersections
        .into_iter()
        .filter_map(|i| match i {
            SurfaceSurfaceIntersection::Curve(c) => Some(*c),
            _ => None,
        })
        .collect();
    assert_eq!(curves.len(), 1);
    let trims = PairTrims::of(sides, &tolerance).expect("their boundaries");
    read(&curves[0], sides, &trims, &tolerance)
}

fn lying(at: (f64, f64), radius: f64) -> Vec<Lying> {
    let (plate, rod) = (plate(), rod(at.0, at.1, radius));
    with_curve((&plate, top(&plate)), (&rod, wall(&rod)), |c, s, t, tol| {
        let chain = Chain::of(c, s, t, tol).expect("a chain");
        chain.stretches.iter().map(|s| s.lying[0]).collect()
    })
}

fn pieces(at: (f64, f64), radius: f64) -> Vec<CurveOnSurface> {
    let (plate, rod) = (plate(), rod(at.0, at.1, radius));
    with_curve((&plate, top(&plate)), (&rod, wall(&rod)), |c, s, t, tol| {
        let chain = Chain::of(c, s, t, tol).expect("a chain");
        trimmed(c, &chain, s, t).kept
    })
}

fn ends(piece: &CurveOnSurface) -> [Point3; 2] {
    let (t0, t1) = piece.curve_3d.parameter_range();
    [t0, t1].map(|t| piece.curve_3d.point_at(t))
}

#[test]
fn a_ring_clear_of_the_boundary_is_one_stretch() {
    assert_eq!(lying((2.0, 2.0), 1.0), [Lying::Inside]);
    let whole = pieces((2.0, 2.0), 1.0);
    assert!(whole.len() == 1 && whole[0].is_closed);
}

#[test]
fn a_ring_over_an_edge_is_cut_on_the_edge() {
    let kept = pieces((2.0, 0.5), 1.0);
    assert_eq!(kept.len(), 1);
    for p in ends(&kept[0]) {
        assert!(p.y.abs() < 1e-9, "{p:?} stands off the edge y = 0");
        assert!(((p.x - 2.0).abs() - 0.75_f64.sqrt()).abs() < 1e-8);
    }
}

/// A ring round the plate's corner lies on it in two stretches.
#[test]
fn a_ring_over_a_corner_is_cut_on_both_edges() {
    let read = lying((0.5, 0.5), 0.6);
    let count = |l: Lying| read.iter().filter(|&&r| r == l).count();
    assert_eq!((count(Lying::Inside), count(Lying::Outside)), (2, 2));
}

/// Touching an edge from inside the ring stays whole; a micron over it, it
/// is two cuts, however shallow, and never joined over what lies outside.
#[test]
fn a_touch_parts_nothing_and_a_shallow_crossing_does() {
    let whole = pieces((2.0, 1.0), 1.0);
    assert!(whole.len() == 1, "{} pieces", whole.len());
    let over = pieces((2.0, 1.0 - 1.0e-6), 1.0);
    assert_eq!(over.len(), 1);
    let [p, q] = ends(&over[0]);
    // Half the chord the edge cuts off.
    let half = (2.0e-6_f64).sqrt();
    assert!((p.distance_to(&q) - 2.0 * half).abs() < 1e-5);
    assert!(p.y.abs() < 1e-9 && q.y.abs() < 1e-9);
}

/// A wall flush with an edge of the plate meets its top along that edge.
#[test]
fn a_curve_along_an_edge_is_said_to_be_along_it() {
    let (plate, post) = (plate(), block((1.0, 0.0, -2.0), (2.0, 1.0, 4.0)));
    let front = flat(&post, Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let read = with_curve((&plate, top(&plate)), (&post, front), |c, s, t, tol| {
        let chain = Chain::of(c, s, t, tol).expect("a chain");
        chain.stretches.iter().map(|s| s.lying).collect::<Vec<_>>()
    });
    assert!(
        read.iter()
            .any(|[a, b]| matches!(a, Lying::Along(_)) && *b == Lying::Inside),
        "{read:?}"
    );
}

/// An edge exactly one tolerance off the other face's wall is beside the
/// wall's curves and on it alike. It was beside them alone: the edge's whole
/// length read as one touch, and the cuts at its ends were made one and found
/// again in turn, for ever.
#[test]
fn a_curve_exactly_a_tolerance_off_an_edge_is_along_it() {
    let linear = Tolerance::default().linear();
    // At 10 the gap measures a rounding over the tolerance; at 4, under it.
    for gap in [-linear, 0.5 * linear, linear] {
        let (a, b) = (
            block((0.0, 0.0, 0.0), (10.0, 10.0, 10.0)),
            block((10.0 + gap, 3.0, 0.0), (10.0, 10.0, 10.0)),
        );
        let side = flat(&a, Point3::new(0.0, 10.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let facing = flat(
            &b,
            Point3::new(10.0 + gap, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let along = with_curve((&a, side), (&b, facing), |c, sides, trims, tol| {
            let chain = Chain::of(c, sides, trims, tol).expect("a chain");
            let both = |s: &&super::Stretch| matches!(s.lying, [Lying::Along(_), Lying::Inside]);
            chain.stretches.iter().filter(both).count()
        });
        assert_eq!(along, 1, "gap {gap:e}");
    }
}

/// Cuts further apart than the reach stay two.
#[test]
fn cuts_are_joined_only_within_the_reach() {
    let (plate, rod) = (plate(), rod(2.0, 0.5, 1.0));
    let count = |apart: f64| {
        with_curve((&plate, top(&plate)), (&rod, wall(&rod)), |c, _, _, tol| {
            let (t0, t1) = c.curve_3d.parameter_range();
            let speed = c.curve_3d.derivative_at(0.5 * (t0 + t1), 1).length();
            let cut = |t: f64| super::Cut {
                t,
                point: c.curve_3d.point_at(t),
                kind: CutKind::Edge,
                of: None,
            };
            let middle = 0.5 * (t0 + t1);
            let mut chain = Chain {
                cuts: vec![cut(middle), cut(middle + apart / speed)],
                stretches: Vec::new(),
                touches: Vec::new(),
            };
            chain.join_cuts(c, tol);
            chain.cuts.len()
        })
    };
    assert_eq!(count(5.0e-9), 1);
    assert_eq!(count(5.0e-8), 2);
}

/// A ring handed over from seam to seam, as a curve with two ends, is kept
/// whole: its ends are one place, and the ring lies between them. Joined by
/// where they stand alone, they leave nothing of it.
#[test]
fn a_ring_from_seam_to_seam_is_kept_whole() {
    let (plate, rod) = (plate(), rod(2.0, 2.0, 1.0));
    let kept = || {
        with_curve((&plate, top(&plate)), (&rod, wall(&rod)), |c, s, t, tol| {
            let from_seam_to_seam = CurveOnSurface {
                is_closed: false,
                ..c.clone()
            };
            let chain = Chain::of(&from_seam_to_seam, s, t, tol).expect("a chain");
            let cut = trimmed(&from_seam_to_seam, &chain, s, t);
            cut.kept.iter().map(ends).collect::<Vec<_>>()
        })
    };
    let whole = kept();
    assert_eq!(whole.len(), 1);
    assert!(whole[0][0].distance_to(&whole[0][1]) < 1e-9);
    let joined = with_disabled(&[Mechanism::JoinedCutsOverlap], kept);
    assert!(joined.is_empty(), "{joined:?}");
}

/// A flat cut through a ball's poles runs along its seam for half its way.
/// The seam has the ball on both sides, and rounding in the chart said now
/// one, now neither: each reading found another crossing.
#[test]
fn a_ring_along_a_balls_seam_stays_on_the_ball() {
    let quarter = std::f64::consts::FRAC_PI_2;
    for turn in [0.0, 0.7, quarter, quarter + 0.3] {
        let place = Transform3::translation(2.0, 2.0, 0.0);
        let ball = BRep::sphere(1.0)
            .and_then(|b| b.transform(&Transform3::rotation_x(quarter)))
            .and_then(|b| b.transform(&Transform3::rotation_z(turn)))
            .and_then(|b| b.transform(&place))
            .expect("ball");
        let skin = face(&ball, |s| matches!(s, SurfaceGeometry::Sphere { .. }));
        let plate = plate();
        let read = with_curve((&plate, top(&plate)), (&ball, skin), |c, s, t, tol| {
            let chain = Chain::of(c, s, t, tol).expect("a chain");
            chain.stretches.iter().map(|s| s.lying).collect::<Vec<_>>()
        });
        assert!(read.iter().all(|l| *l == [Lying::Inside; 2]), "{read:?}");
    }
}

/// A wall runs out over the plate's edge at a thousandth of a radian and ends
/// 4e-6 past it, 4e-9 off the edge. The plate's edge is met where the wall
/// crosses it, the wall's own edge where it ends: every other pair of these
/// faces has those two places, so neither gives way to the middle of them.
#[test]
fn places_of_two_faces_stay_apart_along_an_edge() {
    let (lean, past) = (1.0e-3, 4.0e-6);
    let end = Point3::new(4.0 + lean * past, 2.0 + past, -0.5);
    let from = Point3::new(4.0 - 3.0 * lean, -1.0, -0.5);
    let back = Vec3::new(-1.0, 0.0, 0.0);
    let corners = [from, end, end + back, from + back];
    let other = BRep::prism(&corners, Vec3::new(0.0, 0.0, 1.0), 1.0).expect("a wall");
    let outer = face(&other, |s| match s {
        SurfaceGeometry::Plane { normal, .. } => normal.x > 0.9,
        _ => false,
    });
    let plate = plate();
    let places = with_curve((&plate, top(&plate)), (&other, outer), |c, s, t, tol| {
        let chain = Chain::of(c, s, t, tol).expect("a chain");
        chain.cuts.iter().map(|c| c.point).collect::<Vec<_>>()
    });
    for place in [Point3::new(4.0, 2.0, 0.0), Point3::new(end.x, end.y, 0.0)] {
        let nearest = places.iter().map(|p| p.distance_to(&place));
        let nearest = nearest.fold(f64::INFINITY, f64::min);
        assert!(nearest < 1.0e-9, "no cut at {place:?}: {places:?}");
    }
}
