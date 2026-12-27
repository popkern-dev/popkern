use super::*;
use popkern_core::geometry::Vec3;
use popkern_core::geometry::uv_projection::project_point_to_uv_near;

/// The z axis's half-angle-45 cone and a parabola's worth of path round its
/// tip: in from the right at `y = -gap`, round behind, out at `y = gap`.
fn round_the_tip(gap: f64, singular: bool) -> Vec<(f64, f64)> {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        half_angle: std::f64::consts::FRAC_PI_4,
    };
    let point = |t: f64| {
        let x = t * t - gap;
        let y = t * gap.sqrt();
        Point3::new(x, y, x.hypot(y))
    };
    let period = std::f64::consts::TAU;
    let project = |p: &Point3, seed: (f64, f64)| {
        let (u, v) = project_point_to_uv_near(&cone, p, seed.0, seed.1)?;
        Some((u + ((seed.0 - u) / period).round() * period, v))
    };
    let followed = Followed {
        point: &point,
        project: &project,
        surface: &cone,
        periods: (Some(period), None),
        singular,
    };
    let start = project(&point(-1.0), (0.0, 1.0)).expect("on the cone");
    let mut run = vec![start];
    followed.station(&[-1.0, 1.0], &mut run).expect("followed");
    run
}

/// A path once round the tip turns a whole period however near the tip it
/// passes, and its run keeps the turn. The negative control reads the two
/// ends alone and sees none of it.
#[test]
fn a_run_round_a_tip_keeps_its_turn() {
    for gap in [1.0e-2, 1.0e-5, 1.0e-8] {
        let turned = |run: &[(f64, f64)]| (run[run.len() - 1].0 - run[0].0).abs();
        let run = round_the_tip(gap, true);
        let whole = std::f64::consts::TAU - 2.0 * (gap.sqrt() / (1.0 - gap)).atan();
        assert!(
            (turned(&run) - whole).abs() < 1.0e-6,
            "{gap}: {}",
            turned(&run)
        );
        assert!(run.len() > 4, "{gap}: {} points", run.len());
        let blind = round_the_tip(gap, false);
        assert!(turned(&blind) < 1.0, "{gap}: {}", turned(&blind));
    }
}

/// A meridian into a ball's pole keeps its longitude to the end, in as many
/// steps as it is asked for.
#[test]
fn a_run_into_a_pole_keeps_the_angle_it_came_in_by() {
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.3, -0.7, 1.9),
        radius: 1.4,
        axis: Vec3::new(0.36, 0.48, 0.8),
    };
    let period = std::f64::consts::TAU;
    let point = |t: f64| ball.point_at(5.7777, 7.0e-4 * (1.0 - t));
    let project = |p: &Point3, seed: (f64, f64)| {
        let (u, v) = project_point_to_uv_near(&ball, p, seed.0, seed.1)?;
        Some((u + ((seed.0 - u) / period).round() * period, v))
    };
    let followed = Followed {
        point: &point,
        project: &project,
        surface: &ball,
        periods: (Some(period), None),
        singular: true,
    };
    let mut run = vec![(5.7777, 7.0e-4)];
    followed
        .station(&[0.0, 0.5, 1.0], &mut run)
        .expect("followed");
    assert_eq!(run.len(), 2, "{run:?}");
    assert!(run.iter().all(|p| (p.0 - 5.7777).abs() < 1.0e-9), "{run:?}");
}
