use super::*;

#[test]
fn a_fillet_that_only_just_fits_is_served_at_every_size() {
    // Inside an arc of radius r, its corner half of r from the middle,
    // the widest ball that touches both has its middle on the bisector.
    for r in [1e-4, 1e-2, 1.0] {
        let fillet = |depth: f64| {
            solve_line_arc_fillet(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 0.5 * r, 0.0),
                r,
                Vec3::new(0.0, 1.0, 0.0),
                0.5 * (1.5 * r - depth),
            )
        };
        for depth in [3e-8, 0.5e-8, 0.0, -0.5e-8] {
            let (_, on_arc, centre) = fillet(depth).unwrap();
            let off = centre.distance_to(&on_arc) - 0.75 * r;
            assert!(off.abs() <= 4e-8, "{r} {depth:e}: {off:e}");
        }
        assert!(fillet(-3e-8).is_err(), "{r}");
    }
}

/// Baseline: the correct bisector must succeed
/// and place the fillet centre at (r, r, 0).
#[test]
fn solve_generic_fillet_accepts_correct_side_root() {
    let curve_a = CurveGeometry::Line {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vec3::new(1.0, 0.0, 0.0),
    };
    let curve_b = CurveGeometry::Line {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vec3::new(0.0, 1.0, 0.0),
    };
    let corner = Point3::new(0.0, 0.0, 0.0);
    let plane_normal = Vec3::new(0.0, 0.0, 1.0);
    let dir_a = Vec3::new(1.0, 0.0, 0.0);
    let dir_b = Vec3::new(0.0, 1.0, 0.0);
    let bisector = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap();
    let r = 0.1_f64;
    let angle = std::f64::consts::FRAC_PI_2;
    let (tp_a, tp_b, fc) = solve_generic_fillet(
        &curve_a,
        &curve_b,
        corner,
        dir_a,
        dir_b,
        bisector,
        plane_normal,
        r,
        angle,
    )
    .unwrap();
    assert!((fc.x - 0.1).abs() < 1e-9);
    assert!((fc.y - 0.1).abs() < 1e-9);
    assert!((tp_a.x - 0.1).abs() < 1e-9);
    assert!(tp_a.y.abs() < 1e-9);
    assert!(tp_b.x.abs() < 1e-9);
    assert!((tp_b.y - 0.1).abs() < 1e-9);
}
