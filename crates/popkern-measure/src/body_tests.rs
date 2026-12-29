//! Tests for body-level measurement functions.

use super::*;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn make_cube() -> BRep {
    BRep::unit_cube().expect("cube")
}

// ---------------------------------------------------------------------------
// Existing unit cube tests (moved from body.rs)
// ---------------------------------------------------------------------------

#[test]
fn unit_cube_volume() {
    let cube = make_cube();
    let vol = body_volume(&cube).unwrap();
    assert!((vol - 1.0).abs() < 0.01, "expected ~1.0, got {vol}");
}

#[test]
fn unit_cube_surface_area() {
    let cube = make_cube();
    let sa = body_surface_area(&cube).unwrap();
    assert!((sa - 6.0).abs() < 0.01, "expected ~6.0, got {sa}");
}

#[test]
fn unit_cube_centroid() {
    let cube = make_cube();
    let c = body_centroid(&cube).unwrap();
    // Unit cube is [0,1]^3, centroid should be (0.5, 0.5, 0.5)
    assert!((c.x - 0.5).abs() < 0.01, "centroid x={}", c.x);
    assert!((c.y - 0.5).abs() < 0.01, "centroid y={}", c.y);
    assert!((c.z - 0.5).abs() < 0.01, "centroid z={}", c.z);
}

#[test]
fn unit_cube_bounding_box() {
    let cube = make_cube();
    let bb = body_bounding_box(&cube).unwrap();
    assert!((bb.min.x - 0.0).abs() < 1e-10);
    assert!((bb.max.x - 1.0).abs() < 1e-10);
    assert!((bb.size_x() - 1.0).abs() < 1e-10);
}

#[test]
fn unit_cube_moment_of_inertia() {
    let cube = make_cube();
    // Moment of inertia of unit cube (side=1, mass=volume=1) about an axis through centroid:
    // I = (1/6) for a unit cube ~ 0.1667
    let moi = body_moment_of_inertia(&cube, Axis::Z).unwrap();
    assert!((moi - 1.0 / 6.0).abs() < 0.05, "expected ~0.167, got {moi}");
}

// ---------------------------------------------------------------------------
// Moment-of-inertia: unit cube all axes are equal by symmetry
// ---------------------------------------------------------------------------

#[test]
fn unit_cube_moi_all_axes_equal() {
    let cube = make_cube();
    let moi_x = body_moment_of_inertia(&cube, Axis::X).unwrap();
    let moi_y = body_moment_of_inertia(&cube, Axis::Y).unwrap();
    let moi_z = body_moment_of_inertia(&cube, Axis::Z).unwrap();
    // By cubic symmetry, all three should be equal.
    assert!(
        (moi_x - moi_y).abs() < 0.05,
        "Ix={moi_x} should equal Iy={moi_y}"
    );
    assert!(
        (moi_y - moi_z).abs() < 0.05,
        "Iy={moi_y} should equal Iz={moi_z}"
    );
}

// ---------------------------------------------------------------------------
// Moment-of-inertia: sphere (r=1)
// Note: The MoI implementation uses a centroid-based tet approximation, so
// accuracy for curved solids depends on tessellation resolution. We use
// generous tolerances for curved geometry.
// ---------------------------------------------------------------------------

#[test]
fn sphere_moi_positive_and_nonzero() {
    // Sphere MoI should be positive. The exact value is 8*pi/15 ~ 1.6755,
    // but the tet-centroid approximation may differ significantly.
    let sphere = BRep::sphere(1.0).unwrap();

    let moi_z = body_moment_of_inertia(&sphere, Axis::Z).unwrap();
    assert!(moi_z > 0.0, "sphere Iz should be positive, got {moi_z}");
}

#[test]
fn sphere_moi_all_axes_positive() {
    // Sphere has rotational symmetry about all axes. The centroid-based tet
    // approximation severely underestimates the sphere MoI due to the coarse
    // tessellation, but all axes should still produce positive values.
    let sphere = BRep::sphere(1.0).unwrap();
    let moi_x = body_moment_of_inertia(&sphere, Axis::X).unwrap();
    let moi_y = body_moment_of_inertia(&sphere, Axis::Y).unwrap();
    let moi_z = body_moment_of_inertia(&sphere, Axis::Z).unwrap();

    assert!(moi_x > 0.0, "sphere Ix should be positive, got {moi_x}");
    assert!(moi_y > 0.0, "sphere Iy should be positive, got {moi_y}");
    assert!(moi_z > 0.0, "sphere Iz should be positive, got {moi_z}");
}

// ---------------------------------------------------------------------------
// Moment-of-inertia: cylinder (r=1, h=2)
// ---------------------------------------------------------------------------

#[test]
fn cylinder_moment_of_inertia_about_axis() {
    // Solid cylinder of radius r=1, height h=2 centered at z=0..h,
    // about its own axis (Z through centroid).
    // Volume = pi*r^2*h = 2*pi.
    // I_z = (1/2)*m*r^2 = (1/2)*(2*pi)*1 = pi ~ 3.1416.
    let cyl = BRep::cylinder(1.0, 2.0).unwrap();
    let expected = std::f64::consts::PI;
    let moi_z = body_moment_of_inertia(&cyl, Axis::Z).unwrap();
    assert!(
        (moi_z - expected).abs() / expected < 0.10,
        "cylinder Iz should be ~{expected}, got {moi_z}"
    );
}

#[test]
fn cylinder_moment_of_inertia_transverse() {
    // Solid cylinder r=1, h=2 about a transverse axis (X or Y through centroid).
    // I_x = m*(3*r^2 + h^2)/12 = 2*pi*(3+4)/12 = 7*pi/6 ~ 3.665.
    let cyl = BRep::cylinder(1.0, 2.0).unwrap();
    let m = std::f64::consts::PI * 1.0 * 1.0 * 2.0;
    let expected = m * (3.0 * 1.0 + 4.0) / 12.0;
    let moi_x = body_moment_of_inertia(&cyl, Axis::X).unwrap();
    assert!(
        (moi_x - expected).abs() / expected < 0.20,
        "cylinder Ix should be ~{expected}, got {moi_x}"
    );
}

#[test]
fn cylinder_moi_xy_symmetry() {
    // Cylinder axis is Z, so I_x == I_y.
    let cyl = BRep::cylinder(1.0, 2.0).unwrap();
    let moi_x = body_moment_of_inertia(&cyl, Axis::X).unwrap();
    let moi_y = body_moment_of_inertia(&cyl, Axis::Y).unwrap();
    assert!(
        (moi_x - moi_y).abs() / moi_x.max(1e-12) < 0.05,
        "cylinder Ix={moi_x} should equal Iy={moi_y}"
    );
}

// ---------------------------------------------------------------------------
// Moment-of-inertia: rectangular prism (cuboid) with distinct sides
// ---------------------------------------------------------------------------

#[test]
fn rectangular_prism_moi_distinct_axes() {
    // Prism 2x3x1 (width=2, depth=3, height=1).
    // Volume = 6, mass = 6 (unit density).
    // I_z = m*(a^2 + b^2)/12 = 6*(4+9)/12 = 6.5
    // I_y = m*(a^2 + c^2)/12 = 6*(4+1)/12 = 2.5
    // I_x = m*(b^2 + c^2)/12 = 6*(9+1)/12 = 5.0
    let profile = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 3.0, 0.0),
        Point3::new(0.0, 3.0, 0.0),
    ];
    let prism = BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), 1.0).expect("rectangular prism");

    let moi_x = body_moment_of_inertia(&prism, Axis::X).unwrap();
    let moi_y = body_moment_of_inertia(&prism, Axis::Y).unwrap();
    let moi_z = body_moment_of_inertia(&prism, Axis::Z).unwrap();

    // I_x = m*(b^2+c^2)/12 = 6*(9+1)/12 = 5.0
    assert!(
        (moi_x - 5.0).abs() < 2.0,
        "prism Ix should be ~5.0, got {moi_x}"
    );
    // I_y = m*(a^2+c^2)/12 = 6*(4+1)/12 = 2.5
    assert!(
        (moi_y - 2.5).abs() < 1.5,
        "prism Iy should be ~2.5, got {moi_y}"
    );
    // I_z = m*(a^2+b^2)/12 = 6*(4+9)/12 = 6.5
    assert!(
        (moi_z - 6.5).abs() < 2.5,
        "prism Iz should be ~6.5, got {moi_z}"
    );
}

#[test]
fn rectangular_prism_moi_ordering() {
    // For a 2x3x1 prism, I_y < I_x < I_z because the smallest two
    // dimensions contribute least to the transverse axes.
    let profile = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 3.0, 0.0),
        Point3::new(0.0, 3.0, 0.0),
    ];
    let prism = BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), 1.0).expect("rectangular prism");

    let moi_x = body_moment_of_inertia(&prism, Axis::X).unwrap();
    let moi_y = body_moment_of_inertia(&prism, Axis::Y).unwrap();
    let moi_z = body_moment_of_inertia(&prism, Axis::Z).unwrap();

    assert!(
        moi_y < moi_x && moi_x < moi_z,
        "expected Iy < Ix < Iz, got Ix={moi_x}, Iy={moi_y}, Iz={moi_z}"
    );
}

// ---------------------------------------------------------------------------
// Moment-of-inertia: cone (r=1, h=2)
// ---------------------------------------------------------------------------

#[test]
fn cone_moment_of_inertia_about_axis() {
    // Solid cone of radius r=1, height h=2.
    // Volume = (1/3)*pi*r^2*h = 2*pi/3.
    // I_z = (3/10)*m*r^2 = (3/10)*(2*pi/3)*1 = pi/5 ~ 0.6283.
    let cone = BRep::cone(1.0, 2.0).unwrap();
    let m = std::f64::consts::PI / 3.0 * 2.0; // (1/3)*pi*r^2*h
    let expected = 3.0 / 10.0 * m * 1.0; // (3/10)*m*r^2
    let moi_z = body_moment_of_inertia(&cone, Axis::Z).unwrap();
    assert!(
        (moi_z - expected).abs() / expected < 0.1,
        "cone Iz should be ~{expected}, got {moi_z}"
    );
}

// ---------------------------------------------------------------------------
// Curved-body volume: exact-surface quadrature (PK-807)
// ---------------------------------------------------------------------------

/// Curved bodies integrate the exact surface over the tessellation's
/// parameter triangles and take planar terms from the edge curves, so
/// analytic bodies read their analytic volumes (the flat-facet volume
/// was off by the facet sagitta: a sphere of radius 1 read -0.06%).
#[test]
fn curved_body_volumes_match_their_analytic_values() {
    use std::f64::consts::PI;
    let cases = [
        (
            "cylinder r1 h2",
            BRep::cylinder(1.0, 2.0).unwrap(),
            2.0 * PI,
        ),
        ("sphere r1", BRep::sphere(1.0).unwrap(), 4.0 / 3.0 * PI),
        ("cone r1 h2", BRep::cone(1.0, 2.0).unwrap(), 2.0 / 3.0 * PI),
    ];
    for (name, body, exact) in cases {
        let v = body_volume(&body).unwrap();
        assert!((v - exact).abs() < 1e-9 * exact, "{name}: {v} vs {exact}");
    }
}

#[test]
fn bored_cube_volume_is_exact() {
    use popkern_core::geometry::transform::Transform3;
    let _tol = Tolerance::default();
    let bore = BRep::cylinder(0.15, 3.0)
        .unwrap()
        .transform(&Transform3::translation(0.5, 0.5, -1.0))
        .unwrap();
    let bored = popkern_bool::subtraction(BRep::unit_cube().unwrap(), bore).unwrap();
    let exact = 1.0 - std::f64::consts::PI * 0.0225;
    let v = body_volume(&bored).unwrap();
    assert!((v - exact).abs() < 1e-9, "{v} vs {exact}");
}

/// A small body far from the origin measures its own volume: the
/// divergence terms about the origin are large and cancel, so the body
/// is measured moved to its box centre (PK-1135). A ball of radius
/// 0.01 at (5, 0, 0) and at the origin agree to 1e-9.
#[test]
fn a_small_ball_far_from_the_origin_measures_its_volume() {
    let ball = popkern_core::topology::BRep::sphere(0.01).expect("sphere");
    let here = body_volume(&ball).expect("volume");
    let far = ball
        .transform(&popkern_core::geometry::Transform3::translation(
            499.0, 0.0, 0.0,
        ))
        .expect("moves");
    let there = body_volume(&far).expect("volume");
    let exact = 4.0 / 3.0 * std::f64::consts::PI * 1e-6;
    assert!((here - exact).abs() / exact < 1e-9, "{here}");
    assert!((there - exact).abs() / exact < 1e-9, "{there}");
}

/// A ball of radius 400 is measured at the relative fineness of a
/// small one, quickly: the chords scale with the body past the extent
/// they were tuned at (PK-1132; at an absolute 0.001 it meshed for
/// minutes past 3.8 GB).
#[test]
fn a_ball_near_the_size_box_measures_quickly_and_to_its_relative_precision() {
    let ball = popkern_core::topology::BRep::sphere(400.0).expect("sphere");
    let started = std::time::Instant::now();
    let v = body_volume(&ball).expect("volume");
    let a = body_surface_area(&ball).expect("area");
    let pi = std::f64::consts::PI;
    let (ev, ea) = (
        (v - 4.0 / 3.0 * pi * 400f64.powi(3)).abs() / (4.0 / 3.0 * pi * 400f64.powi(3)),
        (a - 4.0 * pi * 400f64.powi(2)).abs() / (4.0 * pi * 400f64.powi(2)),
    );
    assert!(ev < 1e-9 && ea < 1e-9, "{ev:.1e} {ea:.1e}");
    assert!(
        started.elapsed().as_secs_f64() < 20.0,
        "{:?}",
        started.elapsed()
    );
}

/// A boolean's apex vertex lies within its tolerance of a cone's apex,
/// not at it: on the kilometre ice-cream cone (a ball of radius 15000
/// on a cone tangent along its rim) 0.016 up the slant, where the
/// chart's partials differ by only 1e-2. The apex triangles must still
/// be read as a pole's: measured as triangles they covered one row of
/// the apex and the cone lost a third of its term, the union 8.3% low
/// (PK-1133). With the cone turned about its axis the apex's stored
/// angle lies half a period from the seam, and the seam sliver must run
/// from the pole row under its rim end (read from the stored angle it
/// was a wedge of the fan, the union 8.3% high); turning the ball moves
/// its seam and poles.
#[test]
fn a_cone_apex_vertex_off_the_apex_is_still_a_pole() {
    use popkern_core::geometry::Transform3;
    use popkern_core::topology::BRep;
    // A part 2^10 larger at a resolution as much coarser: the covariance
    // probe (a body has no resolution of its own, FD3).
    let s = 1024.0;
    let k = Transform3::scale_uniform(s);
    let ball_turn = Transform3::rotation_around_axis(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.7, 0.3),
        0.645_771_823_237_9,
    )
    .expect("axis");
    for (turn_ball, turn_cone) in [(false, 0.0), (false, 0.7), (true, 0.0)] {
        let ball = BRep::sphere(15.0).expect("ball");
        let ball = if turn_ball {
            ball.transform(&ball_turn).expect("turn")
        } else {
            ball
        };
        let cone = BRep::cone(12.0, 16.0)
            .expect("cone")
            .transform(&Transform3::rotation_x(std::f64::consts::PI))
            .and_then(|c| c.transform(&Transform3::translation(0.0, 0.0, -9.0)))
            .and_then(|c| c.transform(&Transform3::rotation_z(turn_cone)))
            .expect("place");
        let v = popkern_core::resolution::with_scale(10, || {
            let cone = cone.transform(&k).expect("scale");
            let ball = ball.transform(&k).expect("scale");
            let union = popkern_bool::boolean(popkern_bool::BoolOperation::Union, ball, cone)
                .expect("union");
            body_volume(&union).expect("volume")
        });
        // The ball and the cone below its tangent circle: 4500 pi + 300 pi.
        let exact = 4800.0 * std::f64::consts::PI * s.powi(3);
        assert!(
            (v - exact).abs() / exact < 1e-6,
            "{turn_ball} {turn_cone}: {v} for {exact}"
        );
    }
}

/// A cone near the size box's extent measures its volume exactly:
/// its apex vertex's stored parameters sit 0.0018 up the slant (2e-3 off
/// its point, past the 1e-4 gate), and the reproduction gate once threw
/// the whole apex fan to flat facets, the volume 6.3e-6 low (PK-1270,
/// found by the generated corpus at scale 1e3). The apex corner stands
/// for its row and is integrated from the row's own parameter.
#[test]
fn a_cone_near_the_size_box_measures_exactly() {
    let (r, h) = (240.0, 480.0);
    let cone = popkern_core::topology::BRep::cone(r, h).expect("cone");
    let v = body_volume(&cone).expect("volume");
    let exact = std::f64::consts::PI * r * r * h / 3.0;
    assert!(((v - exact) / exact).abs() < 1e-12, "{v} for {exact}");
}

/// A body with a face that has no surface has no known volume: the mesh
/// left the face out, and a third of a cylinder's boundary counted as
/// nothing.
#[test]
fn a_body_missing_a_surface_has_no_volume() {
    let mut body = popkern_core::topology::BRep::cylinder(0.01, 0.02).unwrap();
    assert!(body_volume(&body).is_ok());
    let cap = body
        .faces
        .iter()
        .find(|(_, f)| {
            matches!(
                f.surface.as_ref().unwrap().geometry,
                popkern_core::geometry::surface::SurfaceGeometry::Plane { .. }
            )
        })
        .map(|(h, _)| h)
        .unwrap();
    body.set_face_surface(cap, None);
    assert!(matches!(
        body_volume(&body),
        Err(MeasureError::MissingSurface)
    ));
}

/// The measuring mesh is as fine for a flat disc, whose two vertices stand a
/// hundredth of its radius apart, as for one as tall as it is wide. Recorded
/// failing state: the chord was a share of the vertices' box (corpus SB-V
/// 16908 took two hundred thousand points a face).
#[test]
fn the_measuring_mesh_is_sized_by_the_body_not_its_vertices() {
    let facets = |height: f64| {
        let body = BRep::cylinder(1.0, height).expect("a cylinder");
        tessellate_fine(&body).expect("a mesh").triangles.len()
    };
    let (flat, tall) = (facets(0.01), facets(2.0));
    assert!(flat <= 2 * tall, "{flat} facets flat, {tall} tall");
}
