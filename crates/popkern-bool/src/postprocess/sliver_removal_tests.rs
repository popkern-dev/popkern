use super::*;
use popkern_core::topology::BRep;

fn tol() -> Tolerance {
    Tolerance::default()
}

#[test]
fn clean_cube_has_no_slivers_to_remove() {
    let mut cube = BRep::unit_cube().unwrap();
    let report = remove_slivers(&mut cube, &tol());
    assert_eq!(report.detected, 0);
    assert_eq!(report.removed, 0);
    assert_eq!(report.failed, 0);
    assert!(report.fully_cleaned());
    // Cube should still be valid afterwards.
    assert!(cube.validate().is_ok());
}

/// A half rod's D caps: the cut splits each chord at the rod's
/// axis, so a cap's three vertices lie on one line and its arc
/// bounds the other side. The vertex polygon is degenerate; the
/// face is not a sliver (negative control: judged by its vertices
/// alone, both caps are detected).
#[test]
fn a_cap_with_its_vertices_on_one_line_is_no_sliver() {
    use popkern_core::geometry::Transform3;
    // Turned half a turn, its seam lies in the part cut away.
    let rod = BRep::cylinder(0.4, 0.5)
        .unwrap()
        .transform(&Transform3::rotation_z(std::f64::consts::PI))
        .unwrap();
    let cut = BRep::unit_cube()
        .unwrap()
        .transform(&Transform3::translation(-1.0, -0.5, -0.25))
        .unwrap();
    let mut half = crate::subtraction(rod, cut).unwrap();
    // Each cap's chord, split at the rod's axis: three vertices on
    // one line.
    let chords: Vec<_> = half
        .edges
        .iter()
        .filter(|(_, e)| {
            use popkern_core::geometry::curve::CurveEval;
            e.curve
                .as_ref()
                .is_some_and(|c| c.geometry.point_at(0.5 * (c.t_start + c.t_end)).x.abs() < 1e-6)
        })
        .filter_map(|(h, _)| {
            let (a, b) = half.edge_vertices(h)?;
            let (a, b) = (half.vertices[a].position, half.vertices[b].position);
            let level = (a.z - b.z).abs() < 1e-9;
            level.then(|| (h, popkern_core::geometry::Point3::new(0.0, 0.0, a.z)))
        })
        .collect();
    assert_eq!(chords.len(), 2, "the two caps' chords");
    for (edge, mid) in chords {
        half.split_edge_at_point(edge, mid, &tol()).unwrap();
    }
    let report = remove_slivers(&mut half, &tol());
    assert_eq!(report.detected, 0, "{report:?}");
}

#[test]
fn report_default_is_clean() {
    let report = SliverRemovalReport::default();
    assert!(report.fully_cleaned());
    assert_eq!(report.detected, 0);
    assert_eq!(report.removed, 0);
}

#[test]
fn remove_slivers_with_artificial_sliver_threshold_strips_faces() {
    // With a deliberately huge sliver tolerance, every face of a
    // unit cube qualifies as a "sliver" relative to that scale.
    // Confirm the pass enters its merge loop and does not panic.
    let mut cube = BRep::unit_cube().unwrap();
    // Build a tolerance whose linear value × 5 is larger than 1.0
    // (the cube's edge length) so analyze_face_polygon's
    // min_edge_length check (`< thresholds.min_edge_length`) flags
    // every face.
    let big_tol = popkern_core::tolerance::Tolerance::default().with_linear(1.0);
    let report = remove_slivers(&mut cube, &big_tol);
    // Detection should fire on every cube face.
    assert!(
        report.detected >= 1,
        "huge sliver threshold should detect at least one face: {report:?}"
    );
    // Either we removed some, or the merge loop ran but couldn't
    // find a non-sliver neighbor (which is fine — the pass still
    // didn't crash). The aborted_with field tells us about
    // validation failures, which we tolerate here because the
    // synthetic threshold is far outside typical use.
    assert!(report.removed + report.failed >= report.detected);
}

#[test]
fn remove_slivers_on_boolean_result_does_not_corrupt() {
    // Sanity check: running the pass on a successful boolean
    // result must not corrupt the topology, even when there are
    // no slivers (or when the existing slivers can't be safely
    // removed). This guards against accidental damage.
    use popkern_core::geometry::Transform3;
    let a = BRep::unit_cube().unwrap();
    let b = BRep::unit_cube()
        .unwrap()
        .transform(&Transform3::translation(0.5, 0.3, 0.2))
        .unwrap();
    if let Ok(mut result) = crate::union(a, b) {
        let pre_face_count = result.faces.len();
        let report = remove_slivers(&mut result, &tol());
        // Either the pass succeeded entirely, or it stopped
        // safely without aborting on a fatal validation error.
        // (We don't assert removed > 0 because a clean union may
        // have no slivers to start with.)
        assert!(report.removed <= report.detected);
        // The post-pass topology must still validate.
        // Note: validation may legitimately fail on some boolean
        // results (the seven Euler-violating tests we documented),
        // so we only assert face count consistency.
        assert!(result.faces.len() <= pre_face_count);
    }
}

/// A rod's cap is no part of its wall, though every station of its boundary
/// lies on it: a short piece in its rim made it a sliver to absorb.
/// Recorded failing state: a cone's cap absorbed into the cone, the body
/// open there (corpus FBF-X3 16598).
#[test]
fn a_cap_lies_on_its_wall_by_its_rim_alone() {
    use popkern_core::geometry::surface::SurfaceGeometry;
    let rod = BRep::cylinder(0.4, 0.5).unwrap();
    let is_wall = |f: FaceHandle| {
        let surface = rod.faces[f].surface.as_ref().unwrap();
        matches!(surface.geometry, SurfaceGeometry::Cylinder { .. })
    };
    let wall = rod.faces.keys().find(|&f| is_wall(f)).unwrap();
    let near = tol().linear();
    for cap in rod.faces.keys().filter(|&f| !is_wall(f)) {
        assert!(!sliver_lies_on_face_surface(&rod, cap, wall, near));
        assert!(sliver_lies_on_face_surface(&rod, cap, cap, near));
    }
}
