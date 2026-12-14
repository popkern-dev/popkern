//! Where a rolling ball rests at a corner all of whose edges are rounded
//! (PK-1395).
//!
//! At a corner of `n` planar faces with every edge rounded at one
//! radius `r`, the rounded solid is the union of the balls of radius `r`
//! inside it. Their centres fill the corner moved in by `r`: the region
//! within every face plane moved in by `r`. Three faces leave one point
//! there, the ball touching all three. Four or more need not: the planes
//! moved in meet in several points joined by short lines, as a hip
//! roof's do. Each point is a ball at rest on three or more faces (a
//! patch of its sphere), and each line is a ball rolling between two
//! faces that share no edge (a strip of its cylinder). On a pyramid
//! over a rectangle the apex splits in two balls and the ridge between
//! them.
//!
//! The faces and the side the ball is on are read from the rounds: a
//! round's rail on a face is the ball's foot there, its axis the ball's
//! centre. So a corner of concave edges reads the same, the ball
//! rolling on the open side. A corner whose edges are not all of one
//! sense has a face two of whose rounds sit on opposite sides, and is
//! refused, as is one where some edge carries no round.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Vec3};

use crate::fillet_surface::FilletSurfaceResult;

/// A face plane of the corner, as the ball sees it: `normal` points from
/// the ball's centre to its foot, and feet satisfy `normal · p = offset`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Support {
    pub(crate) normal: Vec3,
    pub(crate) offset: f64,
}

/// One ball at rest: its centre and the supports it touches.
#[derive(Debug, Clone)]
pub(crate) struct RestingBall {
    pub(crate) center: Point3,
    pub(crate) touches: Vec<usize>,
}

/// A ball rolling between two supports that share no edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Ridge {
    pub(crate) balls: [usize; 2],
    pub(crate) supports: [usize; 2],
}

/// The balls and ridges of a corner. Round `round_order[k]` runs between
/// support `k` and support `k + 1`.
#[derive(Debug, Clone)]
pub(crate) struct CornerOpening {
    pub(crate) radius: f64,
    pub(crate) supports: Vec<Support>,
    pub(crate) round_order: Vec<usize>,
    pub(crate) balls: Vec<RestingBall>,
    pub(crate) ridges: Vec<Ridge>,
    /// The ball round `round_order[k]` ends at.
    pub(crate) end_ball: Vec<usize>,
}

/// A round read as supports: its two rails' planes.
struct Round {
    supports: [usize; 2],
}

impl CornerOpening {
    /// The opening the rounds `surfaces` leave at their corner, or why
    /// there is none. `tol` is the linear tolerance: two places within it
    /// are one.
    pub(crate) fn of(surfaces: &[FilletSurfaceResult], tol: f64) -> Result<Self, String> {
        let n = surfaces.len();
        if n < 3 {
            return Err(format!("{n} rounds bound no corner"));
        }
        let mut radius = 0.0f64;
        let mut supports: Vec<Support> = Vec::new();
        let mut rounds = Vec::with_capacity(n);
        for (k, s) in surfaces.iter().enumerate() {
            let SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius: r,
            } = &s.surface
            else {
                return Err(format!("round {k} is not a circular cylinder"));
            };
            if k == 0 {
                radius = *r;
            } else if (r - radius).abs() > tol.max(1e-7 * radius) {
                return Err(format!("the rounds' radii differ: {radius} and {r}"));
            }
            let axis = axis.normalized().ok_or("a round without an axis")?;
            let mut own = [0; 2];
            for (slot, rail) in own.iter_mut().zip([&s.trim_curve_1, &s.trim_curve_2]) {
                let support = support_under(rail, *origin, axis, *r, tol)
                    .ok_or_else(|| format!("round {k} does not rest on two planes"))?;
                *slot = match supports.iter().position(|p| p.is(&support, *r, tol)) {
                    Some(i) => i,
                    None => {
                        supports.push(support);
                        supports.len() - 1
                    }
                };
            }
            if own[0] == own[1] {
                return Err(format!("round {k} rests on one plane"));
            }
            rounds.push(Round { supports: own });
        }
        let round_order = cyclic(&rounds, supports.len())?;
        // Renumber the supports along the cycle.
        let mut order = Vec::with_capacity(n);
        for k in 0..n {
            let (prev, here) = (
                &rounds[round_order[(k + n - 1) % n]],
                &rounds[round_order[k]],
            );
            let shared = here
                .supports
                .iter()
                .find(|s| prev.supports.contains(s))
                .ok_or("the rounds do not close a cycle")?;
            order.push(*shared);
        }
        let supports: Vec<Support> = order.iter().map(|&i| supports[i]).collect();
        let balls = resting_balls(&supports, radius, tol);
        if balls.is_empty() {
            return Err("no ball rests in the corner".into());
        }
        let ridges = ridges(&balls, n);
        // A tree: the balls' lines never close a loop round a corner.
        if ridges.len() + 1 != balls.len() {
            return Err(format!(
                "{} balls joined by {} ridges",
                balls.len(),
                ridges.len()
            ));
        }
        let end_ball = (0..n)
            .map(|k| {
                let mut on = (0..balls.len()).filter(|&b| {
                    [k, (k + 1) % n]
                        .iter()
                        .all(|s| balls[b].touches.contains(s))
                });
                match (on.next(), on.next()) {
                    (Some(b), None) => Ok(b),
                    _ => Err(format!("round {k} of the cycle ends at no single ball")),
                }
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            radius,
            supports,
            round_order,
            balls,
            ridges,
            end_ball,
        })
    }

    /// Where ball `b` touches support `s`.
    pub(crate) fn foot(&self, b: usize, s: usize) -> Point3 {
        self.balls[b].center + self.supports[s].normal * self.radius
    }

    /// The balls resting on support `s`, from `from` to `to` along its
    /// ridges (both included).
    pub(crate) fn path_on(&self, s: usize, from: usize, to: usize) -> Result<Vec<usize>, String> {
        let mut path = vec![from];
        while let Some(&at) = path.last() {
            if at == to {
                return Ok(path);
            }
            let next = self
                .ridges
                .iter()
                .filter(|r| r.supports.contains(&s))
                .filter_map(|r| match r.balls {
                    [a, b] if a == at => Some(b),
                    [a, b] if b == at => Some(a),
                    _ => None,
                })
                .find(|b| !path.contains(b));
            match next {
                Some(b) => path.push(b),
                None => break,
            }
        }
        Err(format!("no ridges join balls {from} and {to} on face {s}"))
    }
}

impl Support {
    /// Whether two readings are one plane with the ball on one side.
    fn is(&self, other: &Support, radius: f64, tol: f64) -> bool {
        (self.normal - other.normal).length() * radius <= tol
            && (self.offset - other.offset).abs() <= 10.0 * tol
    }
}

/// The plane under a round's rail, or `None` when the rail does not keep
/// to one ruling of the round. Read along the rail's middle half: an end
/// may have been moved onto another corner (7.6e-5 off its ruling, r 0.1).
fn support_under(
    rail: &popkern_core::geometry::NurbsCurve,
    origin: Point3,
    axis: Vec3,
    radius: f64,
    tol: f64,
) -> Option<Support> {
    let (t0, t1) = rail.parameter_range();
    let radial = |f: f64| {
        let d = rail.point_at(t0 + (t1 - t0) * f) - origin;
        d - axis * d.dot(&axis)
    };
    let first = radial(0.5);
    let gate = (10.0 * tol).max(1e-6 * radius);
    for f in [0.25, 0.375, 0.5, 0.625, 0.75] {
        let r = radial(f);
        if (r.length() - radius).abs() > gate || (r - first).length() > gate {
            return None;
        }
    }
    let normal = first.normalized()?;
    // Through the rail, square to the ball's foot: the axis and the
    // radius give it exactly, the fitted rail only to its own fit.
    let offset = normal.dot(&(origin - Point3::new(0.0, 0.0, 0.0))) + radius;
    Some(Support { normal, offset })
}

/// The rounds in cyclic order, each sharing one support with the next.
fn cyclic(rounds: &[Round], supports: usize) -> Result<Vec<usize>, String> {
    let n = rounds.len();
    if supports != n {
        return Err(format!(
            "{n} rounds rest on {supports} planes: an edge of the corner is not rounded, or its \
             edges are not all of one sense"
        ));
    }
    let mut order = vec![0];
    let mut through = rounds[0].supports[1];
    while order.len() < n {
        let at = order[order.len() - 1];
        let next = (0..n)
            .find(|&k| k != at && !order.contains(&k) && rounds[k].supports.contains(&through))
            .ok_or("the rounds do not close a cycle")?;
        let [a, b] = rounds[next].supports;
        through = if a == through { b } else { a };
        order.push(next);
    }
    if through != rounds[0].supports[0] {
        return Err("the rounds do not close a cycle".into());
    }
    Ok(order)
}

/// Every point the supports moved in by `radius` meet in that lies
/// within all of them.
fn resting_balls(supports: &[Support], radius: f64, tol: f64) -> Vec<RestingBall> {
    let n = supports.len();
    let depth = |s: &Support, c: &Point3| {
        s.normal.dot(&(*c - Point3::new(0.0, 0.0, 0.0))) - (s.offset - radius)
    };
    let mut balls: Vec<RestingBall> = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let Some(c) = meet([&supports[i], &supports[j], &supports[k]], radius) else {
                    continue;
                };
                if supports.iter().any(|s| depth(s, &c) > tol)
                    || balls.iter().any(|b| b.center.distance_to(&c) <= tol)
                {
                    continue;
                }
                let touches = (0..n)
                    .filter(|&s| depth(&supports[s], &c).abs() <= tol)
                    .collect();
                balls.push(RestingBall { center: c, touches });
            }
        }
    }
    balls
}

/// Where three supports moved in by `radius` meet.
fn meet([a, b, c]: [&Support; 3], radius: f64) -> Option<Point3> {
    let (bc, ca, ab) = (
        b.normal.cross(&c.normal),
        c.normal.cross(&a.normal),
        a.normal.cross(&b.normal),
    );
    let det = a.normal.dot(&bc);
    if det.abs() < 1e-9 {
        return None;
    }
    let p = (bc * (a.offset - radius) + ca * (b.offset - radius) + ab * (c.offset - radius))
        * (1.0 / det);
    Some(Point3::new(p.x, p.y, p.z))
}

/// The lines joining two balls: two supports both touch, sharing no edge.
fn ridges(balls: &[RestingBall], n: usize) -> Vec<Ridge> {
    let mut out = Vec::new();
    for a in 0..balls.len() {
        for b in a + 1..balls.len() {
            let both: Vec<usize> = balls[a]
                .touches
                .iter()
                .copied()
                .filter(|s| balls[b].touches.contains(s))
                .collect();
            if let [s, t] = both[..]
                && (s + 1) % n != t
                && (t + 1) % n != s
            {
                out.push(Ridge {
                    balls: [a, b],
                    supports: [s, t],
                });
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "rolling_ball_opening_tests.rs"]
mod rolling_ball_opening_tests;
