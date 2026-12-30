use super::*;
use crate::geometry::intersection::degeneracy::DefaultDegeneracyHandler;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::surface::SurfaceEval as _;
use crate::geometry::{Point3, Vec3};

#[test]
fn a_cones_entry_band_stops_at_its_tip() {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis,
        half_angle: 0.5,
    };
    // A window from the tip, one short of it, one of the other half.
    for (window, padded, wanted) in [
        ((0.0, 1.0), (-0.01, 1.01), (0.0, 1.01)),
        ((0.5, 1.0), (0.495, 1.005), (0.495, 1.005)),
        ((-1.0, 0.5), (-1.015, 0.515), (-1.015, 0.515)),
    ] {
        assert_eq!(short_of_tip(&cone, window, padded), wanted);
    }
    let rod = SurfaceGeometry::Cylinder {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis,
        radius: 1.0,
    };
    let padded = (-0.01, 1.01);
    assert_eq!(short_of_tip(&rod, (0.0, 1.0), padded), padded);
}

/// A tube of four cubic spans round, its chart clamped and closed: past its
/// seam the last span runs on, off the tube.
fn tube() -> SurfaceGeometry {
    const K: f64 = 0.552_284_749_830_793_4;
    let round = [
        (1.0, 0.0),
        (1.0, K),
        (K, 1.0),
        (0.0, 1.0),
        (-K, 1.0),
        (-1.0, K),
        (-1.0, 0.0),
        (-1.0, -K),
        (-K, -1.0),
        (0.0, -1.0),
        (K, -1.0),
        (1.0, -K),
        (1.0, 0.0),
    ];
    let mut knots_u = vec![0.0];
    for k in 0..5 {
        knots_u.extend([f64::from(k); 3]);
    }
    knots_u.push(4.0);
    let points = round
        .iter()
        .flat_map(|&(x, y)| [0.0, 1.0].map(|z| Point3::new(x, y, z)));
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 3,
        degree_v: 1,
        knots_u,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: points.collect(),
        weights: vec![1.0; 26],
        num_u: 13,
        num_v: 2,
    })
}

#[test]
fn seeds_past_a_seam_all_name_the_one_curve() {
    let tube = tube();
    let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.5),
        normal: z,
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: y,
    };
    let seeds: Vec<(MarchSample, bool)> = (1..8)
        .map(|k| {
            let u1 = -0.2 * f64::from(k);
            let point = tube.point_at(u1, 0.5);
            assert!((point.x.hypot(point.y) - 1.0).abs() > 1e-3, "off the tube");
            let (u2, v2) = (point.x, point.y);
            let v1 = 0.5;
            (
                MarchSample {
                    point,
                    u1,
                    v1,
                    u2,
                    v2,
                },
                false,
            )
        })
        .collect();
    let mut curves = Vec::new();
    let wide = (-2.0, 2.0);
    march_seeds(
        (&tube, ((0.0, 4.0), (0.0, 1.0))),
        (&floor, (wide, wide)),
        seeds,
        (&Tolerance::default(), &DefaultDegeneracyHandler),
        &mut curves,
    )
    .unwrap();
    assert_eq!(curves.len(), 1);
}

/// A loop the windows cut is an arc, its ends on their edges; whole, it is
/// closed (corpus WG-E 12706: an arc called closed was bent shut).
#[test]
fn a_loop_cut_by_the_windows_is_no_loop() {
    let at = |k: usize| {
        let a = std::f64::consts::TAU * (k % 40) as f64 / 40.0;
        MarchSample {
            u1: a.cos(),
            v1: a.sin(),
            u2: a.cos(),
            v2: a.sin(),
            point: crate::geometry::Point3::new(a.cos(), a.sin(), 0.0),
        }
    };
    let whole: Vec<MarchSample> = (0..=40).map(at).collect();
    let closed = [MarchEnd::Closed; 2];
    let tolerance = Tolerance::default();
    let cut = followed_ends(&whole, &whole[5..30], closed, &tolerance);
    assert!(!cut.is_closed);
    assert_eq!(cut.ends, [CurveEnd::SurfaceEdge; 2]);
    // Cut on one side only, the other end is the loop's own start.
    let cut = followed_ends(&whole, &whole[..30], closed, &tolerance);
    assert!(!cut.is_closed);
    assert_eq!(cut.ends, [CurveEnd::SurfaceEdge; 2]);
    let kept = followed_ends(&whole, &whole, closed, &tolerance);
    assert!(kept.is_closed);
    assert_eq!(kept.ends, [CurveEnd::Closed; 2]);
}
