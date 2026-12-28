//! Each kind of sliver cured, and its like left alone.

use popkern_core::decision::record;
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::mechanism::{Mechanism, with_disabled};
use popkern_core::resolution::with_scale;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::{Sliver, SliverKind, SliverLeft, cure_slivers, find_slivers};
use crate::decision::BoolDecision;

/// A part's size: a centimetre.
const SIZE: f64 = 0.01;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn counts(b: &BRep) -> (usize, usize, usize) {
    (b.faces.len(), b.edges.len(), b.vertices.len())
}

fn prism(profile: &[(f64, f64)]) -> BRep {
    let profile: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), SIZE).unwrap()
}

/// A block `width` across, one upright edge cut off by a face with corners
/// `cut` from where it stood.
fn cut_corner(width: f64, cut: f64) -> BRep {
    prism(&[
        (0.0, 0.0),
        (width, 0.0),
        (width, SIZE - cut),
        (width - cut, SIZE),
        (0.0, SIZE),
    ])
}

/// What a boolean made at a finer resolution, where a sliver is a face.
fn made_finer(build: impl FnOnce() -> BRep) -> BRep {
    with_scale(-12, build)
}

/// `b` cured of its one sliver.
fn cured(mut b: BRep, kind: fn(SliverKind) -> bool) -> BRep {
    let found = find_slivers(&b, &tolerance());
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(kind(found[0].kind), "{found:?}");
    let before = b.clone();
    let off = with_disabled(&[Mechanism::SliverCures], || {
        cure_slivers(&mut b, &tolerance())
    });
    assert!(off.cured.is_empty(), "the control cures nothing");
    assert_eq!(counts(&b), counts(&before));
    let (report, log) = record(|| cure_slivers(&mut b, &tolerance()));
    assert_eq!(report.cured, found, "{report:?}");
    let said = log.details::<BoolDecision>().filter_map(|d| match d {
        BoolDecision::SliverCured(s) => Some(*s),
        _ => None,
    });
    assert_eq!(said.collect::<Vec<Sliver>>(), found);
    let defects = b.validate_all();
    assert!(defects.is_empty(), "{defects:?}");
    assert!(find_slivers(&b, &tolerance()).is_empty());
    b
}

fn stands(mut b: BRep) {
    let before = counts(&b);
    assert_eq!(find_slivers(&b, &tolerance()), []);
    assert_eq!(
        cure_slivers(&mut b, &tolerance()),
        super::SliverReport::default()
    );
    assert_eq!(counts(&b), before);
}

#[test]
fn a_long_thin_face_becomes_an_edge() {
    let b = cured(cut_corner(SIZE, 4e-9), |k| k == SliverKind::LongEdge);
    assert_eq!(counts(&b), (6, 12, 8), "a block again");
}

#[test]
fn a_long_thin_face_with_corners_on_one_side_becomes_two_edges() {
    let mut b = cut_corner(SIZE, 4e-9);
    let at = Point3::new(SIZE, SIZE - 4e-9, 0.3 * SIZE);
    let on = |e| super::measure::foot_on(&b, e, &at).distance_to(&at) < 1e-12;
    let edge = b.edges.keys().find(|&e| on(e)).unwrap();
    b.split_edge_at_point(edge, at, &tolerance()).unwrap();
    let b = cured(b, |k| k == SliverKind::LongEdge);
    assert_eq!(counts(&b), (6, 13, 9), "the corner stays a vertex");
}

#[test]
fn a_narrow_face_wider_than_the_resolution_stands() {
    stands(cut_corner(SIZE, 2e-8));
}

/// A face 5.7e-9 wide is under the resolution, and more than a tenth of a
/// wall 5e-8 across beside it: it is meant.
#[test]
fn a_thin_face_beside_a_wall_nearly_as_thin_stands() {
    stands(cut_corner(5e-8, 4e-9));
}

#[test]
fn a_short_edge_becomes_a_vertex() {
    for (from_end, short) in [(5e-9, true), (3e-8, false)] {
        let mut b = cut_corner(SIZE, 0.3 * SIZE);
        let before = counts(&b);
        let at = Point3::new(0.0, 0.0, from_end);
        let on = |e| {
            let foot = super::measure::foot_on(&b, e, &at);
            foot.distance_to(&at) == 0.0
        };
        let edge = b.edges.keys().find(|&e| on(e)).unwrap();
        b.split_edge_at_point(edge, at, &tolerance()).unwrap();
        if short {
            let b = cured(b, |k| matches!(k, SliverKind::ShortEdge(_)));
            assert_eq!(counts(&b), before);
        } else {
            stands(b);
        }
    }
}

/// A rod with a step in it: the ledge is a ring `step` wide.
fn stepped_rod(step: f64) -> BRep {
    made_finer(|| {
        let up = Transform3::translation(0.0, 0.0, SIZE);
        let thick = BRep::cylinder(0.4 * SIZE, SIZE).unwrap();
        let thin = BRep::cylinder(0.4 * SIZE - step, SIZE).unwrap();
        crate::union(thick, thin.transform(&up).unwrap()).unwrap()
    })
}

#[test]
fn a_ring_between_two_loops_becomes_one_loop() {
    let plain = counts(&stepped_rod(5e-9));
    let b = cured(stepped_rod(5e-9), |k| k == SliverKind::Ring);
    assert_eq!(b.faces.len() + 1, plain.0);
    stands(stepped_rod(3e-8));
}

/// A block with one corner cut off by a face `across` wide, and a cone with
/// its tip cut off by a disc.
fn specks(across: f64) -> [BRep; 2] {
    let block = |size: f64, at: [f64; 3]| {
        let profile = [(0.0, 0.0), (size, 0.0), (size, size), (0.0, size)];
        let profile = profile.map(|(x, y)| Point3::new(at[0] + x, at[1] + y, at[2]));
        BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), size).unwrap()
    };
    let corner = made_finer(|| {
        // Its three planes run through the points `across` along each edge.
        let a = across;
        let axis = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
        let level = Transform3::rotation_around_axis(
            Point3::new(0.0, 0.0, 0.0),
            axis,
            -(1.0_f64 / 3.0_f64.sqrt()).acos(),
        );
        let cutter = block(SIZE, [-0.5 * SIZE, -0.5 * SIZE, -SIZE]);
        let cutter = cutter.transform(&level.unwrap()).unwrap();
        let third = Transform3::translation(a / 3.0, a / 3.0, a / 3.0);
        crate::subtraction(block(SIZE, [0.0; 3]), cutter.transform(&third).unwrap()).unwrap()
    });
    let tip = made_finer(|| {
        let cone = BRep::cone(SIZE, SIZE).unwrap();
        let top = block(SIZE, [-0.5 * SIZE, -0.5 * SIZE, SIZE - across]);
        crate::subtraction(cone, top).unwrap()
    });
    [corner, tip]
}

#[test]
fn a_speck_becomes_a_vertex() {
    let [corner, tip] = specks(4e-9);
    let b = cured(corner, |k| k == SliverKind::Thin);
    assert_eq!(counts(&b), (6, 12, 8), "a block again");
    let b = cured(tip, |k| k == SliverKind::Thin);
    assert_eq!(b.faces.len(), 2, "a cone again");
    specks(3e-8).into_iter().for_each(stands);
}

#[test]
fn slivers_side_by_side_are_left_and_said() {
    let w = 4e-9;
    let mut b = prism(&[
        (0.0, 0.0),
        (SIZE, 0.0),
        (SIZE, SIZE - 2.0 * w),
        (SIZE - 0.5 * w, SIZE - 0.5 * w),
        (SIZE - 2.0 * w, SIZE),
        (0.0, SIZE),
    ]);
    let before = counts(&b);
    let report = cure_slivers(&mut b, &tolerance());
    assert_eq!(report.cured, []);
    let why: Vec<SliverLeft> = report.left.iter().map(|l| l.1).collect();
    assert_eq!(why, [SliverLeft::BesideSliver; 2]);
    assert_eq!(counts(&b), before);
}
