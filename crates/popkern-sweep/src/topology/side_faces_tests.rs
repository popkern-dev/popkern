use super::*;
use popkern_core::geometry::Point3;

/// Build a simple bilinear surface patch.
fn bilinear_patch(z_start: f64, z_end: f64) -> NurbsSurface {
    NurbsSurface {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(1.0, 0.0, z_start),
            Point3::new(1.0, 0.0, z_end),
            Point3::new(0.0, 1.0, z_start),
            Point3::new(0.0, 1.0, z_end),
        ],
        num_u: 2,
        num_v: 2,
        weights: vec![1.0; 4],
    }
}

/// Build a simple cap curve.
fn cap_curve(z: f64) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(1.0, 0.0, z), Point3::new(0.0, 1.0, z)],
        weights: vec![1.0, 1.0],
    }
}

#[test]
fn single_span_closed_produces_solid() {
    let surface = bilinear_patch(0.0, 5.0);
    let start_cap = vec![cap_curve(0.0)];
    let end_cap = vec![cap_curve(5.0)];
    let tol = Tolerance::default();

    let result = build_sweep_topology(&[surface], &start_cap, &end_cap, true, tol, None);
    assert!(result.is_ok(), "topology failed: {:?}", result.err());

    let brep = result.unwrap(); // ok in tests
    // Single span closed: V=2, E=3, F=3 (side + 2 caps)
    assert_eq!(brep.vertices.len(), 2, "expected 2 vertices");
    // Edges: 1 bottom + 1 top + 1 seam = 3
    // But we have add_edge creating twin pairs, so 3 edges in the edge slotmap
    // Actually bottom and top are self-loops (same vertex both ends for single span)
    // and the seam connects start to end vertex.
    assert!(
        brep.faces.len() >= 3,
        "expected >= 3 faces, got {}",
        brep.faces.len()
    );
}

#[test]
fn open_profile_produces_sheet() {
    let surface = bilinear_patch(0.0, 5.0);
    let tol = Tolerance::default();

    let result = build_sweep_topology(&[surface], &[], &[], false, tol, None);
    assert!(result.is_ok(), "topology failed: {:?}", result.err());

    let brep = result.unwrap(); // ok in tests
    assert_eq!(brep.vertices.len(), 4, "expected 4 vertices");
    assert_eq!(brep.edges.len(), 4, "expected 4 edges");
    assert_eq!(brep.faces.len(), 1, "expected 1 face");
}

#[test]
fn empty_surfaces_returns_error() {
    let tol = Tolerance::default();
    let result = build_sweep_topology(&[], &[], &[], true, tol, None);
    assert!(result.is_err());
}

#[test]
fn multi_span_closed_topology() {
    let s1 = bilinear_patch(0.0, 5.0);
    let s2 = bilinear_patch(0.0, 5.0);
    let start_caps = vec![cap_curve(0.0), cap_curve(0.0)];
    let end_caps = vec![cap_curve(5.0), cap_curve(5.0)];
    let tol = Tolerance::default();

    let result = build_sweep_topology(&[s1, s2], &start_caps, &end_caps, true, tol, None);
    assert!(result.is_ok(), "topology failed: {:?}", result.err());

    let brep = result.unwrap(); // ok in tests
    // 2 spans: V=4, E=6, F=4 (2 side + 2 caps)
    assert_eq!(brep.vertices.len(), 4, "expected 4 vertices");
    assert!(
        brep.faces.len() >= 4,
        "expected >= 4 faces, got {}",
        brep.faces.len()
    );
}
