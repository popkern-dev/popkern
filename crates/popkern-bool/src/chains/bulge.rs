//! Where an edge goes through a surface on either side of a touch.
//!
//! An edge that passes through a surface and back within the resolution
//! touches it, at the top of its bulge, and what is cut there is cut at the
//! top. The two places it goes through may stand a thousand resolutions apart,
//! though, and a curve that crosses the edge crosses it at one of them: asked
//! only whether it passes the top, one arm of a crossing beside a cone's rim
//! did and the other, 5e-6 from it, did not (corpus CC-V 10897).

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};

use super::face_trim::Meeting;
use super::leeway::{Leeway, at};
use super::passes::Run;

/// The least a bulge is told from rounding by, in resolutions.
const LEAST: f64 = 1.0e-3;
/// The first step out from the top, a share of the edge's range.
const FIRST: f64 = 1.0e-9;
/// Halvings of a step a crossing was found in.
const HALVINGS: usize = 60;

/// Where `curve`, touching `surface` at `t` within `reach`, goes through it on
/// either side; none where it does not on both, or not by more than rounding.
pub(super) fn bulge(
    curve: &CurveGeometry,
    (t0, t1): (f64, f64),
    surface: &SurfaceGeometry,
    (t, reach): (f64, f64),
) -> Option<[Point3; 2]> {
    let height = |s: f64| {
        let p = curve.point_at(s);
        let (u, v) = surface.closest_point(&p)?;
        let n = surface.normal_at(u, v).normalized()?;
        Some((p - surface.point_at(u, v)).dot(&n))
    };
    let top = height(t).filter(|h| h.abs() > LEAST * reach)?;
    let through = |way: f64| {
        let room = if way > 0.0 { t1 - t } else { t - t0 };
        let (mut inside, mut step) = (0.0, FIRST * (t1 - t0));
        let mut out = loop {
            if step > room {
                return None;
            }
            let h = height(t + way * step)?;
            if h * top <= 0.0 {
                break step;
            }
            // Never higher than its top: this is another place.
            if h.abs() > reach {
                return None;
            }
            (inside, step) = (step, 2.0 * step);
        };
        for _ in 0..HALVINGS {
            let middle = 0.5 * (inside + out);
            if height(t + way * middle)? * top > 0.0 {
                inside = middle;
            } else {
                out = middle;
            }
        }
        Some(curve.point_at(t + way * out))
    };
    Some([through(-1.0)?, through(1.0)?])
}

/// The parameters at which `curve` passes `meeting`: its top, or beside it
/// where the edge goes through.
pub(super) fn passes(
    meeting: &Meeting,
    (curve, run): (&CurveOnSurface, &Run<'_>),
    leeway: &Leeway<'_>,
) -> Vec<f64> {
    let place = |p: &Point3| {
        let standing = leeway.place(p);
        let mut near = run.passes(p, leeway.most(standing));
        near.retain(|&t| leeway.passes(t, p, standing));
        near
    };
    let top = place(&meeting.point);
    let Some([a, b]) = meeting.through else {
        return top;
    };
    let width = a.distance_to(&b);
    let (t0, t1) = curve.curve_3d.parameter_range();
    // Whether the curve stays about the bulge from the one to the other.
    let one = |s: f64, t: f64| {
        let middle = 0.5 * (s + t);
        let across = curve.is_closed.then_some(middle + 0.5 * (t1 - t0));
        let near = |m: f64| at(&curve.curve_3d, m).distance_to(&meeting.point) <= width;
        near(s) && near(t) && (near(middle) || across.is_some_and(near))
    };
    let mut beside = place(&a);
    beside.extend(place(&b));
    beside.retain(|&s| !top.iter().any(|&t| one(s, t)));
    top.into_iter().chain(beside).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use popkern_core::geometry::Vec3;
    use popkern_core::geometry::curve::WindowProjection;
    use popkern_core::tolerance::Tolerance;

    /// A circle standing on a plane goes through it on either side of a touch
    /// it is let down by, half a chord out; one that stands on it, or a hair
    /// above, goes through nowhere.
    #[test]
    fn a_touch_goes_through_on_either_side_of_its_bulge() {
        let reach = Tolerance::default().linear_reach();
        let plane = SurfaceGeometry::Plane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 1.0),
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: Vec3::new(0.0, 1.0, 0.0),
        };
        let through = |depth: f64| {
            let circle = CurveGeometry::Circle {
                center: Point3::new(0.0, 0.0, 1.0 - depth),
                normal: Vec3::new(0.0, 1.0, 0.0),
                radius: 1.0,
            };
            let turn = std::f64::consts::TAU;
            let lowest = WindowProjection::new(&circle, 0.0, turn);
            let lowest = lowest.closest(&Point3::new(0.0, 0.0, -1.0));
            assert!((circle.point_at(lowest).z + depth).abs() < 1e-13);
            // The seam may lie at the lowest point: read a turn about it.
            let window = (lowest - 0.4 * turn, lowest + 0.4 * turn);
            bulge(&circle, window, &plane, (lowest, reach))
        };
        let depth = 0.4 * reach;
        let [a, b] = through(depth).expect("a bulge");
        let half = (depth * (2.0 - depth)).sqrt();
        assert!((a.x + b.x).abs() < 1e-11, "{a:?} {b:?}");
        assert!((a.x.abs() - half).abs() < 1e-7 * half, "{a:?}");
        assert!(through(0.0).is_none());
        assert!(through(-depth).is_none());
    }
}
