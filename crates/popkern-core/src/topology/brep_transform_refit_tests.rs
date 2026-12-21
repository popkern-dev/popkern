use crate::geometry::transform::Transform3;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

/// A cube whose one vertex sits `miss` off its edges' curve ends.
fn cube_with_vertex_off(miss: f64) -> (BRep, crate::topology::VertexHandle) {
    let mut brep = BRep::unit_cube(Tolerance::default()).unwrap();
    let v = brep.vertices.keys().next().unwrap();
    let p = brep.vertices[v].position;
    brep.vertices[v].position = crate::geometry::Point3::new(p.x, p.y, p.z + miss);
    (brep, v)
}

/// A curve end 1.2e-9 off its vertex at unit size is 1.2e-6 off at a
/// thousand, past the bare tolerance: the scale records it on the vertex
/// and its edges (generated corpus W at scale 1000, a box split by a
/// NURBS dome, failed closure before any boolean ran).
#[test]
fn a_scaled_curve_end_off_its_vertex_widens_the_vertex() {
    let (brep, v) = cube_with_vertex_off(1.2e-9);
    assert!(brep.validate_all().is_empty(), "valid at unit size");
    let scaled = brep.transform(&Transform3::scale_uniform(1000.0)).unwrap();
    let issues = scaled.validate_all();
    assert!(issues.is_empty(), "scaled body invalid: {issues:?}");
    let tol = scaled.vertex_tolerance(v);
    assert!(tol >= 1.2e-6 * (1.0 - 1e-6), "vertex tolerance {tol}");
    // Every vertex holds its edges' tubes (the contract's ordering): the
    // scaled fits stamp their edges, and their vertices grow with them.
    let census = scaled.tolerance_census();
    assert!(census.holds_contract(), "{census:?}");
}

/// Negative control: the scaled body's curve end really lies past the
/// bare tolerance, so a body left at it fails closure.
#[test]
fn the_scaled_miss_is_past_the_bare_tolerance() {
    let (brep, v) = cube_with_vertex_off(1.2e-9);
    let mut scaled = brep.transform(&Transform3::scale_uniform(1000.0)).unwrap();
    let bare = Tolerance::default().linear();
    scaled.vertices[v].tolerance = Some(bare);
    for e in scaled.edges.keys().collect::<Vec<_>>() {
        scaled.edges[e].tolerance = None;
    }
    let issues = scaled.validate_all();
    // At the stamp (no 10x band) the scaled fits' pcurve deviations are
    // read before the gap; either way the bare body is refused.
    assert!(
        issues.iter().any(|i| {
            let t = i.to_string();
            t.contains("Shell gap") || t.contains("PcurveDeviation") || t.contains("pcurve")
        }),
        "expected the bare body refused: {issues:?}"
    );
}

/// A cone's rim pcurve, a few 1e-10 off its edge at unit size, strays
/// past the resolution once scaled a hundred or a thousand times: the
/// scale-up stamps it by the validator's own reading, so the scaled
/// body validates (the directional trace read lower and let a cone at
/// a metre through unstamped, refused by `validate_all` at 1.5e-8;
/// generated corpus PC-N, FQ-D, SL-N, FD3). Fails with the screen on
/// the directional trace.
#[test]
fn a_scaled_cone_and_cylinder_validate() {
    let tol = Tolerance::default();
    let turn = Transform3::rotation_x(1.1).compose(&Transform3::rotation_z(-0.7));
    for body in [
        BRep::cone(0.9, 1.8, tol).unwrap(),
        BRep::cylinder(0.8, 2.0, tol).unwrap(),
    ] {
        for scale in [100.0, 144.75, 1000.0] {
            let placed = body
                .transform(&turn.compose(&Transform3::scale_uniform(scale)))
                .unwrap();
            let errors = placed.validate_all();
            assert!(errors.is_empty(), "scale {scale}: {:?}", errors.first());
        }
    }
}
