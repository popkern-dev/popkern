//! The foot of a point projected beside a chart's pole.
//!
//! A projection's walk that steps onto a pole row is left with one usable
//! direction there, moves along the meridian it stands on, and ends: its
//! steps are small and the along-parameter never turns. A point 1e-7 from a
//! ball's pole, on the ball, projected 8e-8 beside itself, and the trim
//! test read it as off the face (PK-1428).

use popkern_math::PortableMath;

use crate::geometry::Point3;
use crate::geometry::surface::SurfaceEval;

/// Meridians tried for the one that points at the point.
const MERIDIANS: usize = 32;
/// A partial this much shorter than the other is a pole's.
const COLLAPSED: f64 = 1e-3;
/// Newton steps from the chosen meridian.
const STEPS: usize = 12;
/// The normal equations' determinant against its diagonal: under this the
/// partials are one direction.
const ONE_DIRECTION: f64 = 1e-12;
/// A step this share of the point's rounding ends the walk.
const SETTLED: f64 = 1e-3;

/// `foot` of `point` on `surface`, walked again from the meridian pointing
/// at `point` where it stands beside a pole row; `foot` itself where it does
/// not, or where the walk ends no nearer.
pub(crate) fn settled_foot(
    surface: &dyn SurfaceEval,
    point: &Point3,
    foot: (f64, f64),
) -> (f64, f64) {
    walked(surface, point, foot).unwrap_or(foot)
}

fn walked(surface: &dyn SurfaceEval, point: &Point3, foot: (f64, f64)) -> Option<(f64, f64)> {
    let (at, su, sv) = surface.point_and_first_partials(foot.0, foot.1);
    let before = at.distance_to(point);
    let (a, b) = (su.length(), sv.length());
    if a.min(b) > COLLAPSED * a.max(b) || before == 0.0 {
        return None;
    }
    // `along` runs round the pole, `across` out of it.
    let turned = a > b;
    let uv = |along: f64, across: f64| {
        if turned {
            (across, along)
        } else {
            (along, across)
        }
    };
    let (u_range, v_range) = surface.parameter_range();
    let ((lo, hi), (c0, c1)) = if turned {
        (v_range, u_range)
    } else {
        (u_range, v_range)
    };
    let across = if turned { foot.0 } else { foot.1 };
    if ![lo, hi, c0, c1].iter().all(|t| t.is_finite()) {
        return None;
    }
    let (row, inward) = if across - c0 <= c1 - across {
        (c0, 1.0)
    } else {
        (c1, -1.0)
    };
    let pole = {
        let (u, v) = uv(lo, row);
        surface.point_at(u, v)
    };
    let to = *point - pole;
    let (_, start) = (0..MERIDIANS)
        .filter_map(|k| {
            let along = lo + (hi - lo) * (k as f64 + 0.5) / MERIDIANS as f64;
            let (u, v) = uv(along, row);
            let (su, sv) = surface.first_partials(u, v);
            let (round, out) = if turned { (sv, su) } else { (su, sv) };
            // An edge of the chart that is no pole has a length.
            if round.length() > COLLAPSED * out.length() {
                return None;
            }
            let reach = to.dot(&out.normalized()?) * inward;
            Some((reach, uv(along, row + inward * reach / out.length())))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .filter(|(reach, _)| *reach > 0.0)?;
    let (mut u, mut v) = start;
    for _ in 0..STEPS {
        let (p, su, sv) = surface.point_and_first_partials(u, v);
        let r = *point - p;
        let (a, b, d) = (su.dot(&su), su.dot(&sv), sv.dot(&sv));
        let det = a * d - b * b;
        // Relative: beside a pole the product itself is tiny.
        if det <= ONE_DIRECTION * a * d {
            break;
        }
        let (x, y) = (r.dot(&su), r.dot(&sv));
        let (du, dv) = ((d * x - b * y) / det, (a * y - b * x) / det);
        (u, v) = (
            (u + du).clamp(u_range.0, u_range.1),
            (v + dv).clamp(v_range.0, v_range.1),
        );
        if (du * a.sqrt()).phypot(dv * d.sqrt()) <= SETTLED * f64::EPSILON * point.x.abs().max(1.0)
        {
            break;
        }
    }
    (surface.point_at(u, v).distance_to(point) < before).then_some((u, v))
}

#[cfg(test)]
mod tests {
    use crate::geometry::Point3;
    use crate::geometry::nurbs_surface::NurbsSurface;
    use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
    use crate::geometry::uv_projection::project_point_to_uv_multisheet;

    /// The unit ball as a rational surface, centred away from the origin.
    fn ball() -> NurbsSurface {
        let w = 0.5_f64.sqrt();
        let ring = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let meridian = [(0.0, -1.0), (1.0, -1.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let (mut control_points, mut weights) = (Vec::new(), Vec::new());
        for (i, (x, y)) in ring.into_iter().enumerate() {
            for (j, (rho, z)) in meridian.into_iter().enumerate() {
                control_points.push(Point3::new(2.0 + rho * x, rho * y - 1.0, 3.0 + z));
                weights.push([1.0, w][i % 2] * [1.0, w][j % 2]);
            }
        }
        NurbsSurface {
            degree_u: 2,
            degree_v: 2,
            knots_u: vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
            knots_v: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            control_points,
            num_u: 9,
            num_v: 5,
            weights,
        }
    }

    /// A point on the ball beside either pole is its own foot, for both
    /// projectors. Recorded failing state: 2e-8 to 8e-8 off, the seed's
    /// meridian kept.
    #[test]
    fn a_point_beside_a_pole_projects_onto_itself() {
        let ball = ball();
        let geometry = SurfaceGeometry::Nurbs(ball.clone());
        for off in [1e-10, 5e-9, 2.6e-8, 1e-7, 1e-6, 1e-4] {
            for v in [off, 1.0 - off] {
                for u in [0.03, 0.137, 0.41, 0.762, 0.9026] {
                    let p = ball.point_at(u, v);
                    let feet = [
                        ball.closest_point(&p),
                        project_point_to_uv_multisheet(&geometry, &p),
                    ];
                    for foot in feet {
                        let (a, b) = foot.unwrap();
                        let miss = ball.point_at(a, b).distance_to(&p);
                        assert!(miss <= 1e-12, "({u}, {v}) read at ({a}, {b}), {miss:e} off");
                    }
                }
            }
        }
    }
}
