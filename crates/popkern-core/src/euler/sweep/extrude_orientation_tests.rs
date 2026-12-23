use super::*;

/// A full cylinder's wall: its outline runs round one rim and back round
/// the other, so its area cancels and the sign read before was rounding's.
#[test]
fn a_full_cylinder_wall_is_oriented_by_its_base_edge() {
    let mut body = BRep::cylinder(0.3, 0.7).unwrap();
    let wall = body
        .faces
        .iter()
        .find(|(_, f)| {
            matches!(
                f.surface.as_ref().unwrap().geometry,
                SurfaceGeometry::Cylinder { .. }
            )
        })
        .map(|(h, _)| h)
        .unwrap();
    let up = Vec3::new(0.0, 0.0, 0.7);
    let low = body
        .loop_cycle(body.faces[wall].outer_loop)
        .into_iter()
        .filter(|&f| body.fin_end(f) == Some(body.half_edges[f].origin))
        .min_by(|&a, &b| {
            let z = |f: HalfEdgeHandle| body.vertices[body.half_edges[f].origin].position.z;
            z(a).total_cmp(&z(b))
        })
        .unwrap();
    let stored = body.faces[wall].surface.clone().unwrap();
    let outline = winding_orientation(&body, wall, &stored.geometry).unwrap();
    assert_eq!(outline, Answer::Undecided(UndecidedReason::SidesAlike));
    let told = side_orientation(&body, wall, low, (&stored.geometry, up)).unwrap();
    assert_eq!(told, stored.orientation);

    // Without a curve on its base edge nothing tells, and it declines.
    let edge = body.half_edges[low].edge;
    body.set_edge_curve(edge, None);
    assert!(matches!(
        side_orientation(&body, wall, low, (&stored.geometry, up)),
        Err(CoreError::FaceOrientationUnknown(f)) if f == wall
    ));
}
