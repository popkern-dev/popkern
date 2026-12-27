//! A plane's open cuts of a cone: a parabola, a branch of a hyperbola, and
//! what is too near a parabola to say.
//!
//! From its vertex, with `x` along its axis and `y` across, each is
//! `y² = 2p·x + k·x²`: `k` is zero for a parabola, above it for a hyperbola,
//! and nothing happens as it passes zero. A long ellipse is written
//! the same way, from either tip as far as its middle. The arc in the window is written
//! in rational quadratic pieces, each exact, and joined so that the speed
//! runs on through.

use super::*;
use crate::geometry::curve_account::{CurveAccount, CurveEnd, CurveMethod, branch_ends};
use popkern_math::PortableMath;

/// How far past the cone's rows the arc is written, a share of their span.
const PAST_THE_ROWS: f64 = 0.25;

/// The section in its own frame: `vertex + x·along + y·across`.
struct Open {
    vertex: Point3,
    along: Vec3,
    across: Vec3,
    p: f64,
    k: f64,
}

/// A plane, its axes for the chart.
pub(super) type PlaneFrame = (Point3, Vec3, Vec3, Vec3);

/// The open arcs of the cut in the cone's rows. `None` where the chart
/// takes no pcurve of one.
pub(super) fn case_open(
    plane: PlaneFrame,
    (apex, axis, half_angle): (Point3, Vec3, f64),
    rows: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let (po, pn, pu, pv) = plane;
    let rows = (rows.0.min(rows.1), rows.0.max(rows.1));
    let past = PAST_THE_ROWS * (rows.1 - rows.0);
    let mut out = Vec::new();
    // The cone goes on past its tip, its rows there below zero.
    for (side, top) in [(1.0, rows.1 + past), (-1.0, past - rows.0)] {
        if top <= past {
            continue;
        }
        let axis = axis * side;
        let Some((open, height, rise)) = Open::of((po, pn), (apex, axis, half_angle)) else {
            continue;
        };
        let far = (top - height) / rise;
        if far <= tol.linear() {
            continue;
        }
        // An ellipse that ends within reach is two arcs, one from each of
        // its tips to its middle.
        let middle = open.middle().filter(|m| *m <= far);
        let (arcs, ends) = match middle {
            Some(middle) => (
                vec![open.arc(middle)?, open.turned_about().arc(middle)?],
                [CurveEnd::Continued; 2],
            ),
            None => (vec![open.arc(far)?], branch_ends(false)),
        };
        for curve_3d in arcs {
            let uv_plane = NurbsCurve {
                control_points: curve_3d
                    .control_points
                    .iter()
                    .map(|p| plane_uv_pt(*p, po, pu, pv))
                    .collect(),
                ..curve_3d.clone()
            };
            let uv_cone = on_cone(&curve_3d, (apex, axis, half_angle), (side, rows), tol)?;
            let (curve_uv1, curve_uv2) = if swapped {
                (uv_cone, uv_plane)
            } else {
                (uv_plane, uv_cone)
            };
            out.push(SurfaceSurfaceIntersection::Curve(Box::new(
                CurveOnSurface {
                    curve_3d,
                    curve_uv1,
                    curve_uv2,
                    is_closed: false,
                    account: CurveAccount {
                        ends,
                        ..CurveAccount::exact(CurveMethod::Conic, false)
                    },
                },
            )));
        }
    }
    Some(out)
}

/// An arc's pcurve on the cone, `axis` the way its half runs. A point past
/// the tip is its mirror's in the tip, its row negated.
fn on_cone(
    curve: &NurbsCurve,
    (apex, axis, half_angle): (Point3, Vec3, f64),
    (side, rows): (f64, (f64, f64)),
    tol: &Tolerance,
) -> Option<NurbsCurve> {
    let mirrored = |p: &Point3| if side > 0.0 { *p } else { apex + (apex - *p) };
    let upright = NurbsCurve {
        control_points: curve.control_points.iter().map(mirrored).collect(),
        ..curve.clone()
    };
    let heights = (side * rows.0, side * rows.1);
    let mut uv = cone_uv_curve(&upright, apex, axis * side, half_angle, heights, tol)?;
    for p in &mut uv.control_points {
        p.y *= side;
    }
    Some(uv)
}

impl Open {
    /// The branch on the half of the cone its axis runs through, with the
    /// height of its vertex over the tip and what it rises by along `x`.
    fn of(
        (po, pn): (Point3, Vec3),
        (apex, axis, half_angle): (Point3, Vec3, f64),
    ) -> Option<(Self, f64, f64)> {
        let (sin, cos) = (half_angle.psin(), half_angle.pcos());
        let off = (po - apex).dot(&pn);
        let up = axis.dot(&pn);
        let rise_way = axis - pn * up;
        let rise = rise_way.length();
        let along = rise_way * (1.0 / rise);
        // In the plane through the axis square to the cut, the two rulings
        // are the axis turned by the half angle toward the cut or from it.
        let side = off.signum();
        let ruling = |turn: f64| {
            let out = (pn - axis * up) * (1.0 / rise);
            axis * cos + out * (sin * turn)
        };
        // The one running to the cut the more steeply holds the vertex.
        let to_it = ruling(side);
        let steep = to_it.dot(&pn);
        let t = off / steep;
        if !(t.is_finite() && t > 0.0 && rise > 0.0) {
            return None;
        }
        let vertex = apex + to_it * t;
        let height = t * cos;
        // y² cos² = (X·a)² − cos²·|X|² off the vertex, X = X₀ + x·along.
        let square = cos * cos;
        let k = (rise * rise - square) / square;
        let p = (height * rise - square * (vertex - apex).dot(&along)) / square;
        let open = Self {
            vertex,
            along,
            across: pn.cross(&along),
            p,
            k,
        };
        (p > 0.0).then_some((open, height, rise))
    }

    /// `x` at `y`: the smaller root, with no difference of like numbers.
    fn x_at(&self, y: f64) -> Option<f64> {
        let under = self.p * self.p + self.k * y * y;
        (under > 0.0).then(|| y * y / (self.p + under.sqrt()))
    }

    fn at(&self, (x, y): (f64, f64)) -> Point3 {
        self.vertex + self.along * x + self.across * y
    }

    /// How far along its axis an ellipse's middle is.
    fn middle(&self) -> Option<f64> {
        (self.k < 0.0).then(|| -self.p / self.k)
    }

    /// The same ellipse from its other tip.
    fn turned_about(&self) -> Self {
        let long = -2.0 * self.p / self.k;
        Self {
            vertex: self.vertex + self.along * long,
            along: self.along * -1.0,
            across: self.across * -1.0,
            ..*self
        }
    }

    /// The arc as far as `far` along its axis, both arms, an ellipse's no
    /// further than its middle.
    fn arc(&self, far: f64) -> Option<NurbsCurve> {
        let widest = (far * (2.0 * self.p + self.k * far)).max(0.0).sqrt();
        // Where the arc has turned most of the way to its arms.
        let bend = self.p / self.k.abs().sqrt().max(1.0);
        let mut ys = vec![0.0];
        let mut y = bend;
        while 4.0 * y < 3.0 * widest {
            ys.push(y);
            y *= 2.0;
        }
        let mut arms: Vec<(f64, f64)> = ys
            .iter()
            .map(|&y| Some((self.x_at(y)?, y)))
            .collect::<Option<_>>()?;
        arms.push((far, widest));
        let other = arms.iter().skip(1).rev().map(|&(x, y)| (x, -y));
        let ends: Vec<(f64, f64)> = other.chain(arms.iter().copied()).collect();
        let mut curve = NurbsCurve {
            degree: 2,
            knots: vec![0.0; 3],
            control_points: vec![self.at(*ends.first()?)],
            weights: vec![1.0],
        };
        // A piece leaves its start at 2w·|T − A| a unit of its own span, and
        // reaches its end at 2w·|B − T|: the next one's span matches them.
        let mut speed: Option<f64> = None;
        let mut knot = 0.0;
        for pair in ends.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            let (corner, weight) = self.piece(a, b)?;
            let far_from = |q: (f64, f64)| (corner.0 - q.0).phypot(corner.1 - q.1);
            let span = speed.map_or(1.0, |s| 2.0 * weight * far_from(a) / s);
            speed = Some(2.0 * weight * far_from(b) / span);
            knot += span;
            curve.control_points.extend([self.at(corner), self.at(b)]);
            curve.weights.extend([weight, 1.0]);
            curve.knots.extend([knot, knot]);
        }
        curve.knots.push(knot);
        for k in &mut curve.knots {
            *k /= knot;
        }
        Some(curve)
    }

    /// The corner of the arc's triangle from `a` to `b`, where its tangents
    /// meet, and the corner's weight.
    fn piece(&self, a: (f64, f64), b: (f64, f64)) -> Option<((f64, f64), f64)> {
        // The tangent at (x₀, y₀): y₀·y = p(x + x₀) + k·x₀·x.
        let (ka, kb) = (self.p + self.k * a.0, self.p + self.k * b.0);
        let det = kb * a.1 - ka * b.1;
        let x = self.p * (b.1 * a.0 - a.1 * b.0) / det;
        let y = self.p * (kb * a.0 - ka * b.0) / det;
        // The corner is the pole of the chord, so the arc crosses the line
        // to it from the chord's middle where the two squares balance.
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let middle = 0.25 * (dy * dy - self.k * dx * dx);
        let corner = y * y - x * (2.0 * self.p + self.k * x);
        let square = middle / corner;
        (square.is_finite() && square > 0.0).then(|| ((x, y), square.sqrt()))
    }
}

#[cfg(test)]
#[path = "plane_cone_open_tests.rs"]
mod tests;
