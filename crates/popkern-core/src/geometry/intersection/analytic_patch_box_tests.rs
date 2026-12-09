use super::*;
use std::f64::consts::TAU;

/// The surface over the rectangle at a dense grid lies in the box, and
/// each face of the box is reached by a sample within `slack` (a sample
/// grid comes within its sagitta of an extreme).
fn assert_exact(surface: &SurfaceGeometry, u: (f64, f64), v: (f64, f64), slack: f64) {
    let b = analytic_patch_box(surface, u, v).expect("an analytic patch box");
    let n = 400;
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for i in 0..=n {
        for j in 0..=n {
            let uu = u.0 + (u.1 - u.0) * i as f64 / n as f64;
            let vv = v.0 + (v.1 - v.0) * j as f64 / n as f64;
            let p = surface.point_at(uu, vv);
            for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
        }
    }
    let (bmin, bmax) = ([b.min.x, b.min.y, b.min.z], [b.max.x, b.max.y, b.max.z]);
    for k in 0..3 {
        assert!(
            lo[k] >= bmin[k] - 1e-12,
            "axis {k}: sample {} below box {}",
            lo[k],
            bmin[k]
        );
        assert!(
            hi[k] <= bmax[k] + 1e-12,
            "axis {k}: sample {} above box {}",
            hi[k],
            bmax[k]
        );
        assert!(
            lo[k] - bmin[k] < slack,
            "axis {k}: box min {} loose of {}",
            bmin[k],
            lo[k]
        );
        assert!(
            bmax[k] - hi[k] < slack,
            "axis {k}: box max {} loose of {}",
            bmax[k],
            hi[k]
        );
    }
}

fn tilted() -> Vec3 {
    Vec3::new(0.2950763923513458, -0.6930366293031296, 0.6577462680403983)
}

#[test]
fn a_cylinder_patch_box_holds_the_surface_exactly() {
    let s = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.3, -0.2, 1.0),
        axis: tilted(),
        radius: 0.8,
    };
    assert_exact(&s, (0.0, TAU), (-1.0, 3.0), 1e-4);
    assert_exact(&s, (0.4, 1.3), (0.2, 0.5), 1e-4);
    assert_exact(&s, (5.9, 7.1), (-0.3, 0.1), 1e-4);
}

#[test]
fn a_cone_patch_box_holds_the_surface_exactly() {
    let s = SurfaceGeometry::Cone {
        apex: Point3::new(0.8090271830290336, 2.1702023566317137, -1.9558880567501176),
        axis: tilted(),
        half_angle: 0.30587887140485215,
    };
    assert_exact(&s, (0.0, TAU), (0.9, 4.8), 1e-4);
    assert_exact(&s, (2.0, 2.9), (2.5, 3.1), 1e-4);
    // Across the apex onto the other nappe.
    assert_exact(&s, (1.0, 4.0), (-0.5, 0.7), 1e-4);
}

#[test]
fn a_sphere_patch_box_holds_the_surface_and_its_inner_extremes() {
    let s = SurfaceGeometry::Sphere {
        center: Point3::new(1.0, -2.0, 0.5),
        radius: 1.5,
        axis: tilted(),
    };
    assert_exact(&s, (0.0, TAU), (0.0, PI), 1e-4);
    assert_exact(&s, (0.3, 2.2), (0.4, 2.1), 1e-4);
    assert_exact(&s, (5.5, 6.9), (1.2, 2.9), 1e-4);
}

/// A seeding window padded past a pole runs the colatitude below 0 or
/// above π: the chart reaches a point of colatitude θ at longitude L also
/// as (L + π, −θ) and (L + π, 2π − θ), so the sphere's extremes over the
/// pole are inside such a patch though no (L, θ) of theirs is (scene 791:
/// a sphere's patch culled, its closed curve with a NURBS face lost).
#[test]
fn a_sphere_patch_past_a_pole_holds_the_extremes_over_it() {
    let s = SurfaceGeometry::Sphere {
        center: Point3::new(1.0, -2.0, 0.5),
        radius: 1.5,
        axis: tilted(),
    };
    assert_exact(&s, (0.3, 2.2), (-0.8, 0.5), 1e-4);
    assert_exact(&s, (1.0, 1.6), (2.5, 3.9), 1e-4);
    assert_exact(&s, (-1.0, 0.4), (-1.5, 4.6), 1e-4);
    assert_exact(&s, (4.0, 7.5), (-0.4, 3.6), 1e-4);
}

#[test]
fn a_plane_has_no_analytic_patch_box() {
    let s = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    assert!(analytic_patch_box(&s, (0.0, 1.0), (0.0, 1.0)).is_none());
}
