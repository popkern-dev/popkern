use std::f64::consts::FRAC_1_SQRT_2;

use super::nurbs_gauss_newton_single;
use crate::geometry::Point3;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::surface::SurfaceGeometry;

/// The unit ball as a clamped rational surface of revolution, closed along
/// u, its poles the rows v = 0 and v = 1.
fn ball() -> NurbsSurface {
    let w = FRAC_1_SQRT_2;
    let round = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
    ];
    let profile = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
    ];
    let mut control_points = Vec::new();
    let mut weights = Vec::new();
    for (x, y, a) in round {
        for (r, z, b) in profile {
            control_points.push(Point3::new(r * x, r * y, z));
            weights.push(a * b);
        }
    }
    let quarters = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsSurface {
        degree_u: 2,
        degree_v: 2,
        knots_u: quarters.to_vec(),
        knots_v: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        num_u: 9,
        num_v: 5,
        control_points,
        weights,
    }
}

/// A place 4e-4 from the pole, sought from the far side of it: the pole is
/// no foot, though a descent clamped onto its row can go no further. Its
/// distance was returned as if the point were off the ball by that much.
#[test]
fn a_descent_over_a_pole_goes_on_to_the_foot() {
    let nurbs = ball();
    let surface = SurfaceGeometry::Nurbs(nurbs.clone());
    for k in 0..32 {
        let to = (f64::from(k) + 0.3) / 32.0;
        let place = nurbs.point_and_first_partials(to, 0.9998).0;
        for turn in [0.2, 0.45, 0.5, 0.7] {
            let from = (to + turn) % 1.0;
            let (u, v) = nurbs_gauss_newton_single(&surface, &nurbs, &place, from, 0.9997)
                .expect("on the ball");
            let off = nurbs.point_and_first_partials(u, v).0.distance_to(&place);
            assert!(off < 1e-10, "to {to} from {from}: {off:e} off");
        }
    }
}

/// On the seam both ends of u name the place: the one on the hint's side is
/// given, so a run continued along it does not leap the chart.
#[test]
fn a_place_on_the_seam_is_named_on_the_hints_side() {
    let nurbs = ball();
    let surface = SurfaceGeometry::Nurbs(nurbs.clone());
    let place = nurbs.point_and_first_partials(0.0, 0.9998).0;
    for (hint, named) in [(0.35, 0.0), (0.02, 0.0), (0.65, 1.0), (0.98, 1.0)] {
        let (u, _) =
            nurbs_gauss_newton_single(&surface, &nurbs, &place, hint, 0.9997).expect("on the ball");
        assert!((u - named).abs() < 1e-9, "from {hint}: named {u}");
    }
}

/// A point followed round the ball over its seam, each foot sought from the
/// last: only the net closes there, and a foot held on the seam stood off the
/// place by as far as the point went on.
#[test]
fn a_followed_foot_goes_on_over_a_clamped_seam() {
    let nurbs = ball();
    for way in [1.0, -1.0] {
        let mut foot = ((0.9 * way + 1.0) % 1.0, 0.45);
        for k in 0..=40 {
            let u = (way * (0.9 + 0.005 * f64::from(k))).rem_euclid(1.0);
            let on = nurbs.point_and_first_partials(u, 0.45).0;
            let place = Point3::new(1.01 * on.x, 1.01 * on.y, 1.01 * on.z);
            foot = nurbs.closest_point_near(&place, foot).expect("a foot");
            let off = nurbs.point_and_first_partials(foot.0, foot.1).0;
            let miss = off.distance_to(&on);
            assert!(miss < 1e-6, "{way}: at {u} the foot is {miss:e} off");
        }
    }
}
