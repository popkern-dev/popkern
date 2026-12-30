//! A rod's side face has corners on its seam only, and a ball's at its poles
//! (PK-1314). What reads a face by a window of its chart must see the side
//! away from the seam too.

use popkern_bool::{BoolOperation, InterferenceMode, boolean_with_wire, interference_check};
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::topology::BRep;

fn wire(from: Point3, to: Point3) -> BRep {
    let mut body = BRep::new();
    let outside = body.outside;
    let a = body.make_acorn(outside, from).expect("a point").vertex;
    let b = body.make_acorn(outside, to).expect("a point").vertex;
    let along = to - from;
    let edge = body.make_wire_edge(outside, a, b).expect("an edge").edge;
    body.set_edge_curve(
        edge,
        Some(CurveOnEdge {
            geometry: CurveGeometry::Line {
                origin: from,
                direction: along * (1.0 / along.length()),
            },
            t_start: 0.0,
            t_end: along.length(),
        }),
    );
    body
}

/// A wire from a round body's middle out through its side, whichever way.
#[test]
fn a_wire_is_cut_at_a_round_face_whichever_way_it_leaves() {
    for (name, body) in [
        ("rod", BRep::cylinder(1.0, 2.0)),
        ("ball", BRep::sphere(1.0)),
    ] {
        let body = body.expect(name);
        for k in 0..12 {
            let angle = 0.1 + f64::from(k) * std::f64::consts::TAU / 12.0;
            let height = if name == "rod" { 1.0 } else { 0.0 };
            let out = Vec3::new(angle.cos(), angle.sin(), 0.0);
            let middle = Point3::new(0.0, 0.0, height);
            let kept = boolean_with_wire(
                BoolOperation::Intersection,
                &body,
                &wire(middle, middle + out * 3.0),
            )
            .expect(name);
            let reach = kept
                .vertices
                .values()
                .map(|v| v.position.distance_to(&middle))
                .fold(0.0, f64::max);
            assert!((reach - 1.0).abs() < 1e-8, "{name} at {angle}: {reach}");
        }
    }
}

/// Two rods crossing, each through the other's side away from its seam.
#[test]
fn rods_crossing_away_from_their_seams_interfere() {
    let rod = BRep::cylinder(0.2, 4.0).expect("rod");
    for k in 0..8 {
        let turn = Transform3::rotation_z(f64::from(k) * std::f64::consts::TAU / 8.0);
        let thick = BRep::cylinder(1.0, 4.0)
            .expect("rod")
            .transform(&turn)
            .expect("turned");
        let across = Transform3::translation(0.0, 0.0, 2.0)
            .compose(&Transform3::rotation_y(std::f64::consts::FRAC_PI_2));
        let pin = rod.transform(&across).expect("laid across");
        let round = |b: &BRep| {
            let side = |f: &popkern_core::topology::Face| {
                f.surface.as_ref().is_some_and(|s| !s.geometry.is_plane())
            };
            b.faces.iter().find(|(_, f)| side(f)).expect("a side").0
        };
        let report = interference_check(&thick, &pin, InterferenceMode::AllPairs);
        let sides = (round(&thick), round(&pin));
        assert!(
            report.interfering_pairs.contains(&sides),
            "turned {k} eighths: {report:?}"
        );
    }
}
