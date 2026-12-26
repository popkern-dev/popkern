use super::*;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::{Point3, Transform3};

fn winding_errors(brep: &BRep) -> Vec<ValidationError> {
    let faces: Vec<FaceHandle> = brep.faces.keys().collect();
    brep.validate_loop_period_winding_among(&faces)
}

/// Valid bodies on every periodic chart kind read clean: cylinder,
/// sphere (pole caps), cone (apex), torus (doubly periodic).
#[test]
fn periodic_primitives_bound_regions() {
    let bodies = [
        ("cylinder", BRep::cylinder(0.5, 2.0)),
        ("sphere", BRep::sphere(1.0)),
        ("cone", BRep::cone(1.0, 2.0)),
        ("torus", BRep::torus(2.0, 0.5)),
        (
            "moved cylinder",
            BRep::cylinder(0.5, 2.0)
                .and_then(|b| b.transform(&Transform3::translation(3.0, -1.0, 0.5))),
        ),
    ];
    for (name, body) in bodies {
        let body = body.expect(name);
        assert!(
            winding_errors(&body).is_empty(),
            "{name}: {:?}",
            winding_errors(&body)
        );
    }
}

/// Negative control: a cylinder side's rim pcurve stretched the long
/// way round (twice the period) leaves the face a net winding.
#[test]
fn a_rim_run_the_long_way_round_is_reported() {
    let mut body = BRep::cylinder(0.5, 2.0).expect("cylinder");
    let side = body
        .faces
        .iter()
        .find(|(_, f)| {
            matches!(
                f.surface.as_ref().map(|s| &s.geometry),
                Some(SurfaceGeometry::Cylinder { .. })
            )
        })
        .map(|(h, _)| h)
        .expect("side face");
    assert!(winding_errors(&body).is_empty());
    // The side's rim half-edge: the pcurve whose u sweeps a full turn.
    let start = body.loops[body.faces[side].outer_loop].half_edge;
    let mut current = start;
    let rim = loop {
        let he = &body.half_edges[current];
        let pc = he.pcurve.as_ref().expect("pcurve");
        let (a, b) = (pc.point_at(pc.t_start), pc.point_at(pc.t_end));
        if (b.x - a.x).abs() > 3.0 {
            break current;
        }
        current = he.next;
        assert_ne!(current, start, "a rim pcurve");
    };
    let pc = body.half_edges[rim].pcurve.as_ref().expect("pcurve");
    let (a, b) = (pc.point_at(pc.t_start), pc.point_at(pc.t_end));
    let long = Point3::new(a.x + 2.0 * (b.x - a.x), b.y, 0.0);
    body.half_edges[rim].pcurve = Some(
        NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::new(a.x, a.y, 0.0), long],
            weights: vec![1.0, 1.0],
        }
        .into(),
    );
    let errors = winding_errors(&body);
    assert!(
        matches!(
            errors.as_slice(),
            [ValidationError::LoopPeriodWinding { face, winding_u, winding_v: 0 }]
                if *face == side && winding_u.abs() == 1
        ),
        "{errors:?}"
    );
}

/// Beside a cone's apex one turn bounds the tip; a rim run twice round
/// bounds nothing. Recorded failing state: every cone and ball was exempt,
/// and a cone's wall cut in two was served with both its rings running one
/// way (PK-1468).
#[test]
fn a_rim_run_twice_round_an_apex_is_reported() {
    let mut body = BRep::cone(1.0, 2.0).expect("cone");
    assert!(winding_errors(&body).is_empty());
    let on_cone = |f: &crate::topology::Face| {
        let surface = f.surface.as_ref().map(|s| &s.geometry);
        matches!(surface, Some(SurfaceGeometry::Cone { .. }))
    };
    let side = body.faces.iter().find(|(_, f)| on_cone(f));
    let side = side.map(|(h, _)| h).expect("side face");
    let start = body.loops[body.faces[side].outer_loop].half_edge;
    let fins = body.loop_half_edges(start).expect("its loop");
    for fin in fins {
        let pc = body.half_edges[fin].pcurve.clone().expect("pcurve");
        let (a, b) = (pc.point_at(pc.t_start), pc.point_at(pc.t_end));
        if (b.x - a.x).abs() > 3.0 {
            let twice = (a.x + 2.0 * (b.x - a.x), b.y);
            let twice = crate::geometry::pcurve::Pcurve::linear((a.x, a.y), twice, 0.0, 1.0);
            body.set_fin_pcurve(fin, Some(twice));
        }
    }
    let found = winding_errors(&body);
    assert!(
        matches!(found.as_slice(), [ValidationError::LoopPeriodWinding { winding_u, .. }] if winding_u.abs() == 2),
        "{found:?}"
    );
}
