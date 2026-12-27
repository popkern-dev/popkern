use super::*;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::surface_kind::SurfaceKind;

fn slits(body: &BRep) -> usize {
    body.edges
        .values()
        .filter(|d| is_slit(body, d, 1e-8))
        .count()
}

/// A ball bounded by its own seam is a whole ball, not a weave.
#[test]
fn a_whole_ball_on_its_seam_has_no_slit() {
    let ball = BRep::sphere(1.0).expect("sphere");
    assert_eq!(slits(&ball), 0);
}

/// Recorded failing state: 19 seams of swept and blended faces were counted
/// over the 300 scenes, a free-form chart having no period of its own.
#[test]
fn a_seam_of_a_closed_free_form_chart_is_no_slit() {
    let mut rod = BRep::cylinder(1.0, 2.0).expect("rod");
    let round = |b: &BRep, f| {
        let s = b.faces[f].surface.as_ref()?;
        (s.geometry.kind() == SurfaceKind::Cylinder).then(|| s.geometry.clone())
    };
    let found = rod.faces.keys().find_map(|f| Some((f, round(&rod, f)?)));
    let (wall, surface) = found.expect("a wall");
    let nurbs = surface.to_nurbs_in_range((0.0, std::f64::consts::TAU), (-2.0, 2.0));
    let free_form = SurfaceGeometry::Nurbs(nurbs);
    assert_eq!(free_form.parameter_range().0, (0.0, std::f64::consts::TAU));
    rod.edit_face_surface(wall, |s| {
        if let Some(s) = s {
            s.geometry = free_form;
        }
    });
    assert_eq!(slits(&rod), 0);
}

/// The same seam with both its copies on one line bounds nothing.
#[test]
fn a_seam_run_out_and_back_on_one_line_is_a_slit() {
    let mut ball = BRep::sphere(1.0).expect("sphere");
    let face = ball.faces.keys().next().expect("a face");
    let first = ball.loops[ball.faces[face].outer_loop].half_edge;
    let back = ball.half_edges[first].mate().expect("a mate");
    let there = ball.half_edges[first].pcurve.as_ref().expect("a pcurve");
    let reversed = there.reversed();
    ball.set_fin_pcurve(back, Some(reversed));
    assert_eq!(slits(&ball), 1);
}

/// A rod's rims are closed edges and no points; one shrunk to its vertex is.
#[test]
fn a_rim_is_no_point_until_it_shrinks_to_one() {
    let rod = BRep::cylinder(1.0, 2.0).expect("rod");
    let rim = rod
        .edges
        .values()
        .find(|d| {
            let h = &rod.half_edges[d.half_edge];
            h.mate()
                .is_some_and(|m| rod.half_edges[m].origin == h.origin)
        })
        .expect("a rim");
    assert!(!is_point(&rod, rim, 1e-8));
    assert!(is_point(&rod, rim, 3.0));
}
