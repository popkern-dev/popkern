//! Contacts a scene's author did not place: an edge of one operand that
//! meets an edge of the other within the resolution.
//!
//! A frustum's rim passes 1.9e-10 from the edge between a block's wall and
//! its dome, a tenth of a millimetre from where the two were steered to
//! touch (FW-V 10115225). The two wedges run through each other there and
//! each less the other is left in two parts that meet at the one place.
//! Which operations that pinches is read here from the wedges alone: the
//! directions out of the place are sorted into the kept and the left out,
//! and a kind in two parts is a pinch.

use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, EdgeHandle};
use popkern_core::validation::FaceUvContainment;

use super::judge::Op;
use super::judge_graze::{Body, passes, point};
use super::mesh_side::MeshSide;
use super::scene::Placed;

/// Directions round the place, and from pole to pole.
const ROUND: usize = 180;
const RISE: usize = 90;

/// Whether edges of both operands meet at `q` so as to pinch what `op`
/// leaves.
pub fn pinches(placed: &Placed, op: Op, q: Point3, linear: f64) -> bool {
    let (a, b) = ((&placed.a, &placed.a_mesh), (&placed.b, &placed.b_mesh));
    met((a, b), q, linear).is_some_and(|(x, y)| parted(&x, &y, op))
}

/// The wedges of the edges of `a` and `b` that meet at `q`.
fn met((a, b): (Body, Body), q: Point3, linear: f64) -> Option<(Wedge, Wedge)> {
    let (e, p) = edge_through(a.0, q, 2.0 * linear)?;
    let (f, _) = edge_through(b.0, p, linear)?;
    Some((Wedge::of(a, e, q)?, Wedge::of(b, f, q)?))
}

/// The edge of `body` passing `q` within `reach`, and its point there.
fn edge_through(body: &BRep, q: Point3, reach: f64) -> Option<(EdgeHandle, Point3)> {
    body.edges.iter().find_map(|(h, e)| {
        let curve = e.curve.as_ref()?;
        Some((h, point(curve, passes(curve, q, reach)?)))
    })
}

/// A body's inside about a place on its edge: between two flat skins.
struct Wedge {
    /// The way out through each.
    out: [Vec3; 2],
    /// Whether the inside is less than half of what is about the place.
    convex: bool,
}

impl Wedge {
    fn of((body, mesh): Body, edge: EdgeHandle, q: Point3) -> Option<Self> {
        let size = body.vertices.values().map(|v| v.position.distance_to(&q));
        let step = 5e-2 * size.fold(0.0, f64::max);
        let curve = body.edges.get(edge)?.curve.as_ref()?;
        let at = passes(curve, q, step)?;
        let along = (point(curve, at + 1e-4) - point(curve, at - 1e-4)).normalized()?;
        let side = MeshSide::new(mesh);
        // Of each face on the edge: the way out of the body, the way into it.
        let mut skins = body.edge_fins(edge).into_iter().filter_map(|fin| {
            let face = body.fin_face(fin)?;
            let s = &body.faces.get(face)?.surface.as_ref()?.geometry;
            let normal = |p: &Point3| {
                let (u, v) = s.closest_point(p)?;
                Some((s.point_at(u, v), s.normal_at(u, v).normalized()?, (u, v)))
            };
            let here = normal(&q)?.1;
            let across = along.cross(&here).normalized()?;
            [across, across * -1.0].into_iter().find_map(|into| {
                let (p, n, (u, v)) = normal(&(q + into * step))?;
                if body.face_uv_trim_containment(face, s, u, v)? == FaceUvContainment::Outside {
                    return None;
                }
                let off = n * (0.2 * step);
                match (side.inside(p + off), side.inside(p - off)) {
                    (false, true) => Some((here, into)),
                    (true, false) => Some((here * -1.0, into)),
                    _ => None,
                }
            })
        });
        let ((n, into), (m, _)) = (skins.next()?, skins.next()?);
        Some(Self {
            out: [n, m],
            convex: into.dot(&m) < 0.0,
        })
    }

    fn holds(&self, d: &Vec3) -> bool {
        let [x, y] = self.out.map(|n| n.dot(d) < 0.0);
        if self.convex { x && y } else { x || y }
    }
}

/// Whether what `op` keeps of the two wedges, or what it leaves out, comes in
/// more than one part.
fn parted(a: &Wedge, b: &Wedge, op: Op) -> bool {
    let kept: Vec<bool> = (0..RISE * ROUND)
        .map(|k| {
            // Off every axis, so no direction lies in a skin drawn along one.
            let z = 1.0 - 2.0 * ((k / ROUND) as f64 + 0.47) / RISE as f64;
            let turn = std::f64::consts::TAU * ((k % ROUND) as f64 + 0.31) / ROUND as f64;
            let r = (1.0 - z * z).sqrt();
            let d = Vec3::new(r * turn.cos(), r * turn.sin(), z);
            let (x, y) = (a.holds(&d), b.holds(&d));
            match op {
                Op::Union => x || y,
                Op::Common => x && y,
                Op::AminusB => x && !y,
                Op::BminusA => y && !x,
            }
        })
        .collect();
    [true, false].into_iter().any(|kind| parts(&kept, kind) > 1)
}

/// How many parts the directions of one kind come in.
fn parts(kept: &[bool], kind: bool) -> usize {
    let mut seen = vec![false; kept.len()];
    let mut count = 0;
    for start in 0..kept.len() {
        if seen[start] || kept[start] != kind {
            continue;
        }
        count += 1;
        let mut open = vec![start];
        seen[start] = true;
        while let Some(k) = open.pop() {
            let (row, col) = (k / ROUND, k % ROUND);
            let mut next = vec![
                row * ROUND + (col + 1) % ROUND,
                row * ROUND + (col + ROUND - 1) % ROUND,
            ];
            // The rows at the poles close over them.
            next.push(if row > 0 {
                k - ROUND
            } else {
                (col + ROUND / 2) % ROUND
            });
            next.push(if row + 1 < RISE {
                k + ROUND
            } else {
                row * ROUND + (col + ROUND / 2) % ROUND
            });
            for n in next {
                if !seen[n] && kept[n] == kind {
                    seen[n] = true;
                    open.push(n);
                }
            }
        }
    }
    count
}

#[cfg(test)]
mod tests {
    use super::super::judge::OPS;
    use super::*;
    use popkern_core::geometry::Transform3;
    use popkern_mesh::{TessellationOptions, TriMesh, tessellate};

    /// The operations pinched where a cube's top edge along x meets the bottom
    /// edge along y of another, turned about there and raised by `rise`
    /// resolutions.
    fn pinched(rise: f64, other: impl Fn(BRep) -> BRep) -> Vec<Op> {
        let linear = popkern_core::resolution::linear();
        let cube = |t: Transform3| BRep::unit_cube().expect("a cube").transform(&t);
        // Its top edge along x through the origin, the body below and behind.
        let a = cube(Transform3::translation(-0.5, -1.0, -1.0)).expect("placed");
        let b = other(cube(Transform3::translation(0.0, -0.5, 0.0)).expect("placed"));
        let b = b
            .transform(&Transform3::translation(0.0, 0.0, rise * linear))
            .expect("raised");
        let mesh = |b: &BRep| -> TriMesh {
            tessellate(b, &TessellationOptions::default()).expect("a mesh")
        };
        let (m, n) = (mesh(&a), mesh(&b));
        let q = Point3::new(0.0, 0.0, 0.0);
        let Some((x, y)) = met(((&a, &m), (&b, &n)), q, linear) else {
            return Vec::new();
        };
        OPS.into_iter().filter(|&op| parted(&x, &y, op)).collect()
    }

    fn turned(t: Transform3) -> impl Fn(BRep) -> BRep {
        move |b| b.transform(&t).expect("turned")
    }

    /// Wedges run through each other pinch both differences; ones that touch
    /// from outside pinch the union; edges three resolutions apart do not meet.
    #[test]
    fn edges_that_meet_pinch_what_their_wedges_part() {
        let up = |t: Transform3| t.compose(&Transform3::rotation_y(-std::f64::consts::FRAC_PI_4));
        // Hanging by its edge across the other's: down through its corner.
        let through = Transform3::rotation_x(std::f64::consts::PI - 0.8);
        assert_eq!(
            pinched(0.4, turned(up(through))),
            [Op::AminusB, Op::BminusA]
        );
        assert!(pinched(3.0, turned(up(through))).is_empty());
        // Standing on the other's edge, all of it above.
        let above = Transform3::rotation_x(-0.8);
        assert_eq!(pinched(0.4, turned(up(above))), [Op::Union]);
    }
}
