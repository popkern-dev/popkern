//! Line-torus intersection algorithm.
//!
//! Along the line the torus's equation is a quartic, positive outside the
//! tube and negative in it. Its stationary points are the places where the
//! line is nearest the surface or deepest in the tube, and they are what
//! decides: one within the tangency band of the surface is a touch, a
//! single contact there; between two that are not, one in the tube and one
//! out of it, the line crosses once. So a touch is decided by distance, as
//! the line x cylinder arm decides it, never by how the equation's roots
//! happened to round (PK-789, PK-1144).

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::intersection::{SurfaceCurveIntersection, coordinate_scale};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;
use popkern_math::interval::Interval;
use popkern_math::roots::{Bracket, Certainty, Roots, derivative, real_roots};

/// A torus read along a line, whose parameter is counted from the point
/// of the line nearest the torus's centre: the numbers are then the size
/// of the torus, wherever the line's own origin is.
struct TorusAlongLine {
    /// The nearest point and the direction, from the centre.
    near: Vec3,
    direction: Vec3,
    axis: Vec3,
    major: f64,
    minor: f64,
}

impl TorusAlongLine {
    /// The quartic's coefficients, ascending. With `s(t) = |p + t d|² +
    /// R² − r²` it is `s² − 4R² ρ²`, `ρ²` the squared distance from the
    /// axis.
    fn equation(&self) -> [Interval; 5] {
        let of = |v: &Vec3| [v.x, v.y, v.z].map(Interval::point);
        let dot = |a: [Interval; 3], b: [Interval; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (p, d, a) = (of(&self.near), of(&self.direction), of(&self.axis));
        let (major, minor) = (Interval::point(self.major), Interval::point(self.minor));
        let (pa, da) = (dot(p, a), dot(d, a));
        let (pp, pd, dd) = (dot(p, p), dot(p, d), dot(d, d));
        let gamma = pp + major.sqr() - minor.sqr();
        let four = major.sqr().scale(4.0);
        [
            gamma.sqr() - four * (pp - pa.sqr()),
            (pd * gamma - four * (pd - pa * da).scale(0.5)).scale(4.0),
            pd.sqr().scale(4.0) + (dd * gamma).scale(2.0) - four * (dd - da.sqr()),
            (dd * pd).scale(4.0),
            dd.sqr(),
        ]
    }

    /// The distance from the axis and the height at `t`.
    fn section(&self, t: f64) -> (f64, f64) {
        let p = self.near + self.direction * t;
        let height = p.dot(&self.axis);
        ((p - self.axis * height).length(), height)
    }

    /// How far outside the tube the line is at `t`, negative inside. On a
    /// torus that crosses itself, the nearer of its two sheets, negative
    /// between them: the sign is always the quartic's.
    fn depth(&self, t: f64) -> f64 {
        let (rho, height) = self.section(t);
        let sheet = |centre: f64| (rho - centre).phypot(height) - self.minor;
        let (outer, inner) = (sheet(self.major), sheet(-self.major));
        outer.abs().min(inner.abs()).copysign(outer * inner)
    }

    /// Where the line touches or crosses the torus, ascending. `reach` is
    /// a parameter either way beyond which it is clear of the torus. A
    /// place less than `inside` deep in the surface, or `outside` clear of
    /// it, touches. `None` where the places it turns at were not settled.
    fn contacts(&self, reach: f64, inside: f64, outside: f64) -> Option<Vec<f64>> {
        let equation = self.equation();
        let window = Interval::spanning(-reach, reach);
        let slope = derivative(&equation);
        let Ok(Roots::Brackets(turns)) = real_roots(&slope, window) else {
            return None;
        };
        let turns: Vec<f64> = turns.iter().map(|b| b.place(&slope)).collect();
        // Where the line turns back after coming nearer the tube's middle it
        // may touch from outside, and after going away from it, from inside.
        let rises = |k: usize| {
            let before = if k == 0 { -reach } else { turns[k - 1] };
            self.depth(turns[k]) > self.depth(before)
        };
        let touches = |k: usize| {
            let depth = self.depth(turns[k]);
            if rises(k) {
                -outside <= depth && depth < inside
            } else {
                -inside < depth && depth <= outside
            }
        };
        let mut contacts = Vec::new();
        // The last place clear of the surface, and the touches since.
        let mut clear = -reach;
        let mut touched: Vec<f64> = Vec::new();
        for (k, at) in turns
            .iter()
            .copied()
            .enumerate()
            .chain([(turns.len(), reach)])
        {
            if k < turns.len() && touches(k) {
                touched.push(at);
                continue;
            }
            let nearest = |a: &f64, b: &f64| self.depth(*a).abs().total_cmp(&self.depth(*b).abs());
            if let Some(at) = touched.drain(..).min_by(nearest) {
                contacts.push(at);
            } else if (self.depth(clear) < 0.0) != (self.depth(at) < 0.0) {
                contacts.push(self.crossing(&equation, clear, at));
            }
            clear = at;
        }
        Some(contacts)
    }

    /// The one crossing between a place in the tube and one out of it, the
    /// line not turning between them.
    fn crossing(&self, equation: &[Interval], from: f64, to: f64) -> f64 {
        let found = match real_roots(equation, Interval::spanning(from, to)) {
            Ok(Roots::Brackets(found)) => found,
            Ok(Roots::Everywhere) | Err(_) => Vec::new(),
        };
        let crosses = |b: &&Bracket| match b.certainty {
            Certainty::Simple => true,
            Certainty::Cluster { crosses, .. } => crosses,
        };
        if let Some(root) = found.iter().find(crosses) {
            return root.place(equation).clamp(from, to);
        }
        // The equation could not tell: the distance itself can.
        let (mut from, mut to) = (from, to);
        let inside = self.depth(from) < 0.0;
        loop {
            let middle = 0.5 * (from + to);
            if middle <= from || middle >= to {
                return middle;
            }
            if (self.depth(middle) < 0.0) == inside {
                from = middle;
            } else {
                to = middle;
            }
        }
    }
}

/// Normalize an angle into `[0, 2*pi)`.
fn normalize_angle(a: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    let r = a % tau;
    if r < 0.0 { r + tau } else { r }
}

/// Check if an angle is within `[range_start, range_end]`, handling wrapping.
fn angle_in_range(angle: f64, start: f64, end: f64) -> bool {
    let tau = std::f64::consts::TAU;

    // If the raw range spans a full circle (or more), accept everything.
    if (end - start).abs() >= tau - 1e-12 {
        return true;
    }

    let a = normalize_angle(angle);
    let s = normalize_angle(start);
    let e = normalize_angle(end);

    if s <= e {
        a >= s - 1e-10 && a <= e + 1e-10
    } else {
        a >= s - 1e-10 || a <= e + 1e-10
    }
}

/// Intersect a line `P + t*D` with a torus defined by center, axis, major
/// radius `R`, and minor (tube) radius `r`.
///
/// The torus surface is parameterised as:
///   `u` = angle around major circle (longitude), `v` = angle around tube (latitude).
///
/// Returns intersection points filtered to the given parameter ranges;
/// `None` where the line's equation was not settled, for the general solver
/// to answer.
#[allow(dead_code, clippy::too_many_arguments)]
pub(crate) fn intersect_line_torus(
    line_origin: &Point3,
    line_dir: &Vec3,
    t_range: (f64, f64),
    torus_center: &Point3,
    torus_axis: &Vec3,
    torus_major_radius: f64,
    torus_minor_radius: f64,
    u_range: (f64, f64),
    v_range: (f64, f64),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceCurveIntersection>> {
    // Build the local coordinate frame: axis along Z, perp1 along X, perp2 along Y.
    let Some(axis) = torus_axis.normalized() else {
        return Some(Vec::new());
    };
    let (perp1, perp2) = orthonormal_basis(axis);
    let offset = *line_origin - *torus_center;
    let speed = line_dir.length();
    if !(speed > 0.0 && speed.is_finite()) {
        return Some(Vec::new());
    }

    // Every contact lies in the torus's bounding ball: roots are looked
    // for in the line's transit through it, whatever range the caller
    // asks for (a classification ray's 0..1e6, PK-304).
    let t_center = -offset.dot(line_dir) / (speed * speed);
    let along = TorusAlongLine {
        near: offset + *line_dir * t_center,
        direction: *line_dir,
        axis,
        major: torus_major_radius,
        minor: torus_minor_radius,
    };
    let ball = torus_major_radius + torus_minor_radius + tolerance.linear();
    let nearest = along.near.length();
    if nearest > ball {
        return Some(Vec::new());
    }
    // Past the ball by enough that its ends are clear of the torus.
    let reach = (ball * ball - nearest * nearest).sqrt() / speed;
    let reach = reach * 1.001 + tolerance.linear() / speed;

    // One contact where the line is less than a tolerance deep, none
    // where it is clear by more than rounding.
    let coordinates = coordinate_scale(&[*line_origin, *torus_center]);
    let band = tolerance.tangency_band(coordinates);
    let rounding = 64.0 * f64::EPSILON * (coordinates + ball);
    let contacts = along.contacts(reach, band, rounding)?;

    let mut results = Vec::new();

    for contact in contacts {
        let root = t_center + contact;
        // Check t is within the line's parameter range (with small tolerance)
        if root < t_range.0 - tolerance.parametric_base()
            || root > t_range.1 + tolerance.parametric_base()
        {
            continue;
        }

        // Clamp to exact range boundary
        let t = root.clamp(t_range.0, t_range.1);

        let world_pt = *line_origin + *line_dir * t;
        let from_center = world_pt - *torus_center;
        let local_pt = Vec3::new(
            from_center.dot(&perp1),
            from_center.dot(&perp2),
            from_center.dot(&axis),
        );

        // A torus that crosses itself has an inner sheet its chart does
        // not cover.
        let dist_xy = local_pt.x.phypot(local_pt.y);
        let tube_dist = (dist_xy - torus_major_radius).phypot(local_pt.z);
        if (tube_dist - torus_minor_radius).abs() > tolerance.linear_at_least(1e-6) {
            continue;
        }

        // Compute torus surface parameters
        // u = angle around major circle = atan2(y_local, x_local)
        let u = normalize_angle(local_pt.y.patan2(local_pt.x));

        // v = angle around tube cross-section
        // v = atan2(z_local, dist_to_axis - R)
        let v = normalize_angle(local_pt.z.patan2(dist_xy - torus_major_radius));

        // Filter to u and v ranges
        if !angle_in_range(u, u_range.0, u_range.1) {
            continue;
        }
        if !angle_in_range(v, v_range.0, v_range.1) {
            continue;
        }

        results.push(SurfaceCurveIntersection::Point {
            point: world_pt,
            t,
            u,
            v,
        });
    }

    Some(results)
}

#[cfg(test)]
#[path = "line_torus_tests.rs"]
mod tests;
