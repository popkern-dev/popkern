//! A record that stops for want of a way on inside both its faces. Recorded
//! failing state: such ends were only counted, and the boolean carried on
//! with the piece (28 pieces 1e-7 long between two boxes turned on their
//! common top, corpus BB-O).

use popkern_core::geometry::curve_account::{CurveAccount, CurveEnd};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::uv_projection::project_point_to_uv;

use super::*;

const STOPPED: CurveEnd = CurveEnd::Stopped(CurveStop::NoStepSolves);

/// The face of `body` that holds both points inside it.
fn face_with(body: &BRep, ends: [Point3; 2]) -> FaceHandle {
    let holds = |f: &FaceHandle| ends.iter().all(|p| body.face_interior_holds(*f, p, 1e-8));
    body.faces.keys().find(holds).expect("a face holding them")
}

/// A straight record between two points inside a face of each body.
fn record((a, b): (&BRep, &BRep), run: [Point3; 2], ends: [CurveEnd; 2]) -> IntersectionRecord {
    let line = |p: Point3, q: Point3| NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![p, q],
        weights: vec![1.0; 2],
    };
    let in_chart = |body: &BRep, face: FaceHandle| {
        let surface = &body.faces[face]
            .surface
            .as_ref()
            .expect("a surface")
            .geometry;
        let [p, q] = run.map(|p| {
            let (u, v) = project_point_to_uv(surface, &p).expect("on it");
            assert!(surface.point_at(u, v).distance_to(&p) < 1e-9);
            Point3::new(u, v, 0.0)
        });
        line(p, q)
    };
    let (face_a, face_b) = (face_with(a, run), face_with(b, run));
    IntersectionRecord {
        face_a,
        face_b,
        curve: CurveOnSurface {
            curve_3d: line(run[0], run[1]),
            curve_uv1: in_chart(a, face_a),
            curve_uv2: in_chart(b, face_b),
            is_closed: false,
            account: CurveAccount {
                ends,
                ..CurveAccount::given(false)
            },
        },
        is_tangent: false,
        is_coincident: false,
        residue_owner_a: None,
    }
}

fn settled(
    bodies: (&BRep, &BRep),
    run: [Point3; 2],
    ends: [CurveEnd; 2],
) -> Result<usize, BoolError> {
    let mut records = vec![record(bodies, run, ends)];
    settle_loose_stops(&mut records, bodies, &Tolerance::default())
        .map(|()| records.len())
        .map_err(|d| d.error.expect("an error"))
}

#[test]
fn a_trace_inside_a_shared_area_is_no_curve() {
    let cube = BRep::unit_cube().expect("cube");
    let run = [
        Point3::new(0.4, 0.5, 1.0),
        Point3::new(0.4 + 1e-7, 0.5, 1.0),
    ];
    let bodies = (&cube, &cube);
    let (kept, log) = popkern_core::decision::record(|| settled(bodies, run, [STOPPED; 2]));
    assert_eq!(kept.expect("settled"), 0);
    assert_eq!(log.by_site("TraceInSharedArea").count(), 1);
    // One that only runs into the area is a curve as far as it goes.
    let into = settled(bodies, run, [CurveEnd::Trimmed, STOPPED]);
    assert_eq!(into.expect("settled"), 1);
}

#[test]
fn a_curve_cut_short_across_two_faces_declines() {
    let cube = BRep::unit_cube().expect("cube");
    let across = cube
        .transform(&Transform3::translation(0.5, 0.0, 0.5))
        .expect("moved");
    let bodies = (&cube, &across);
    // The first's top meets the second's side in the line x = 0.5, z = 1.
    let line = |from: f64, to: f64| [Point3::new(0.5, from, 1.0), Point3::new(0.5, to, 1.0)];
    match settled(bodies, line(0.3, 0.6), [CurveEnd::Trimmed, STOPPED]) {
        Err(BoolError::CurveGaveOut { why, at, .. }) => {
            assert_eq!(why, CurveStop::NoStepSolves);
            assert!(at.distance_to(&Point3::new(0.5, 0.6, 1.0)) < 1e-12);
        }
        other => panic!("{other:?}"),
    }
    // One that ends by its own account is whole.
    let whole = settled(bodies, line(0.3, 0.6), [CurveEnd::Trimmed; 2]);
    assert_eq!(whole.expect("settled"), 1);
}
