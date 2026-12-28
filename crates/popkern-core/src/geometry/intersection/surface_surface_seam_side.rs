//! Which side of a chart's seam a curve running along it is on.
//!
//! A point of a seam has two names, a period apart, and rounding picks one
//! at each sample. A change of name between two samples is otherwise the
//! curve crossing the seam: a rounded edge cut along its seam came back as
//! its first 2.3e-5 and lost the rest (a real part, io1-tc-214).

use crate::geometry::chart::ChartDescriptor;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// How near a seam, over its period, a name rounded off it stands. Beside a
/// pole every name is near the seam in space, and there it tells the way
/// the curve goes.
const NEAR: f64 = 1e-3;

/// `samples` with each run standing on a seam named on one side of it: the
/// side it came from, else the one it leaves to, else its first sample's.
pub(super) fn named_on_one_side(
    samples: &[MarchSample],
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    tolerance: &Tolerance,
) -> Vec<MarchSample> {
    let (u1, v1) = ChartDescriptor::periods_of(surfaces.0);
    let (u2, v2) = ChartDescriptor::periods_of(surfaces.1);
    let mut named = samples.to_vec();
    for (axis, period) in [u1, v1, u2, v2].into_iter().enumerate() {
        let Some(p) = period.filter(|p| p.is_finite() && *p > 0.0) else {
            continue;
        };
        let surface = if axis < 2 { surfaces.0 } else { surfaces.1 };
        // The seam a sample stands on, by its own name for it.
        let seam = |s: &MarchSample| {
            let seam = (at(s, axis) / p).round() * p;
            let uv = match axis {
                0 => (seam, s.v1),
                1 => (s.u1, seam),
                2 => (seam, s.v2),
                _ => (s.u2, seam),
            };
            let off = surface.point_at(uv.0, uv.1).distance_to(&s.point);
            let near = (at(s, axis) - seam).abs() <= NEAR * p;
            (near && tolerance.within_linear(off)).then_some(seam)
        };
        let seams: Vec<Option<f64>> = samples.iter().map(seam).collect();
        let mut from = 0;
        for run in seams.chunk_by(|a, b| a.is_some() == b.is_some()) {
            let to = from + run.len();
            let own = run[0].filter(|_| run.iter().any(|s| *s != run[0]));
            if let Some(own) = own {
                let before = from.checked_sub(1).map(|k| at(&samples[k], axis));
                let beside = before.or_else(|| samples.get(to).map(|s| at(s, axis)));
                let side = beside.map_or(own, |x| (x / p).round() * p);
                for s in &mut named[from..to] {
                    *at_mut(s, axis) = side;
                }
            }
            from = to;
        }
    }
    named
}

fn at(s: &MarchSample, axis: usize) -> f64 {
    [s.u1, s.v1, s.u2, s.v2][axis]
}

fn at_mut(s: &mut MarchSample, axis: usize) -> &mut f64 {
    match axis {
        0 => &mut s.u1,
        1 => &mut s.v1,
        2 => &mut s.u2,
        _ => &mut s.v2,
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;

    use super::*;
    use crate::geometry::{Point3, Vec3};

    /// Samples of a plane through a unit tube's axis, `off` the seam by
    /// these angles, a step up the tube each; and the names they get.
    fn names(angles: &[f64]) -> Vec<f64> {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let tube = SurfaceGeometry::Cylinder {
            origin,
            axis,
            radius: 1.0,
        };
        let wall = SurfaceGeometry::Plane {
            origin,
            normal: Vec3::new(0.0, -1.0, 0.0),
            u_axis: Vec3::new(1.0, 0.0, 0.0),
            v_axis: axis,
        };
        let sample = |(k, &u1): (usize, &f64)| {
            let v1 = k as f64 * 0.1;
            let point = tube.point_at(u1, v1);
            MarchSample {
                u1,
                v1,
                u2: point.x,
                v2: point.z,
                point,
            }
        };
        let samples: Vec<MarchSample> = angles.iter().enumerate().map(sample).collect();
        let named = named_on_one_side(&samples, (&tube, &wall), &Tolerance::default());
        named.iter().map(|s| s.u1).collect()
    }

    #[test]
    fn a_run_along_a_seam_keeps_one_name() {
        assert_eq!(names(&[0.0, TAU, 1e-10, TAU]), [0.0; 4]);
        assert_eq!(names(&[TAU, 0.0, 0.0, TAU]), [TAU; 4]);
        // The side it came from, or the one it leaves to.
        assert_eq!(names(&[6.2, 0.0, TAU, 0.0]), [6.2, TAU, TAU, TAU]);
        assert_eq!(names(&[TAU, 0.0, TAU, 0.1]), [0.0, 0.0, 0.0, 0.1]);
    }

    #[test]
    fn a_crossing_keeps_its_names() {
        for angles in [[6.2, TAU, 0.05, 0.1], [6.2, 6.25, 0.0, 0.1]] {
            assert_eq!(names(&angles), angles);
        }
    }
}
