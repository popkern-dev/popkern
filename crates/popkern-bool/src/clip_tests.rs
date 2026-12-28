// Structural lint marker: this file is test code, included via #[cfg(test)] in clip.rs.
#[cfg(test)]
use super::*;
use popkern_core::{
    geometry::{Point3, nurbs_curve::NurbsCurve},
    topology::BRep,
};

fn nurbs_line(p0: Point3, p1: Point3) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![p0, p1],
        weights: vec![1.0, 1.0],
    }
}

// ── face_vertex_positions: invalid half_edge returns empty (line 22) ────

#[test]
fn face_vertex_positions_loop_not_in_brep_returns_empty() {
    use popkern_core::topology::{Face, LoopHandle, ShellHandle};
    let mut brep = BRep::new();
    // Use a default LoopHandle that is NOT inserted into brep.loops.
    let face_h = brep.faces.insert(Face {
        outer_loop: LoopHandle::default(), // not in brep.loops → None branch
        inner_loops: Vec::new(),
        back: ShellHandle::default(),
        front: ShellHandle::default(),
        surface: None,
        name: None,
        tolerance: None,
        role: Default::default(),
    });
    let positions = face_vertex_positions(&brep, face_h);
    assert!(
        positions.is_empty(),
        "face with no loop in brep should return empty positions (line 22)"
    );
}

// ── face_uv_boundary tests ──────────────────────────────────────────────────

#[test]
fn face_uv_boundary_returns_pcurves_for_cube() {
    let cube = BRep::unit_cube().expect("cube");
    let face = cube.faces.keys().next().expect("has faces");
    let boundary = super::face_uv_boundary(&cube, face);
    assert!(
        boundary.is_some(),
        "cube faces should have pcurves on all half-edges"
    );
    let edges = boundary.expect("verified");
    assert_eq!(edges.len(), 4, "cube face has 4 boundary edges");
}

#[test]
fn face_uv_boundary_returns_none_without_pcurves() {
    // Build a face with no pcurves (manual Euler ops, no surface geometry).
    let mut brep = BRep::new();
    let mvfs = brep.mvfs(Point3::new(0.0, 0.0, 0.0)).expect("mvfs");
    let mev1 = brep
        .mev_at_vertex(mvfs.vertex, mvfs.loop_, Point3::new(1.0, 0.0, 0.0))
        .expect("mev1");
    let mev2 = brep
        .mev(mev1.half_edge_twin, Point3::new(1.0, 1.0, 0.0))
        .expect("mev2");
    let mev3 = brep
        .mev(mev2.half_edge_twin, Point3::new(0.0, 1.0, 0.0))
        .expect("mev3");
    let mef_r = brep.mef(mev3.half_edge_twin, mev1.half_edge).expect("mef");
    let boundary = super::face_uv_boundary(&brep, mef_r.face);
    assert!(
        boundary.is_none(),
        "faces without pcurves should return None"
    );
}

// ── clip_curve_wrapped tests ───────────────────────────────────────────

#[test]
fn a_clipped_curve_degree1_clips_correctly() {
    let curve = nurbs_line(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0));
    // Clip to [0.2, 0.8] in parameter space (original range [0, 1]).
    let clipped = super::clip_curve_wrapped(&curve, 0.2, 0.8);
    assert!(clipped.is_some());
    let c = clipped.expect("verified");
    use popkern_core::geometry::curve::CurveEval;
    let (t0, t1) = c.parameter_range();
    let p0 = c.point_at(t0);
    let p1 = c.point_at(t1);
    assert!((p0.x - 2.0).abs() < 1e-6, "start should be at x=2");
    assert!((p1.x - 8.0).abs() < 1e-6, "end should be at x=8");
}

#[test]
fn a_clipped_curve_zero_length_returns_none() {
    let curve = nurbs_line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let result = super::clip_curve_wrapped(&curve, 0.5, 0.5);
    assert!(result.is_none(), "zero-length clip should return None");
}
