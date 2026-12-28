//! Contacts a scene's author did not place: an operand's edge that comes up
//! to the other's surface within the resolution and goes back.
//!
//! A tangent crossing's scene says where the operands were steered to touch
//! and nothing of the rest of their curve. In a cone and a ring part a
//! thousandth of a unit big (CT-V 10114230) the cone's rim, inside the ring,
//! reaches the ring's skin 6e-5 beside the crossing and stands 5.7e-9
//! through it at most: at the resolution the wall left there has no
//! thickness, and the ring less the cone touches itself (PK-1131). Such a
//! decline is right where the geometry shows the graze. It is measured here
//! from the operands alone, never taken from the boolean.

use popkern_core::geometry::CurveOnEdge;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::topology::BRep;
use popkern_core::validation::FaceUvContainment;

use super::judge::Op;
use super::mesh_side::MeshSide;
use super::scene::Placed;

/// Whether every place of `contacts` is one where an edge of one operand
/// grazes the other, or meets an edge of it, so as to pinch what `op` leaves.
pub fn grazes(
    placed: &Placed,
    op: Op,
    contacts: &[popkern_bool::NonManifoldContact],
    linear: f64,
) -> bool {
    let pinched = |q: &Point3| {
        let (a, b) = ((&placed.a, &placed.a_mesh), (&placed.b, &placed.b_mesh));
        // An edge up against the other's skin from inside leaves the other,
        // less the edge's body, no wall; from outside it closes the union's
        // gap.
        let from = |edges, skin, less| match graze(edges, skin, *q, linear) {
            Some(Side::Inside) => op == less,
            Some(Side::Outside) => op == Op::Union,
            None => false,
        };
        from(a, b, Op::BminusA)
            || from(b, a, Op::AminusB)
            || super::judge_crossing::pinches(placed, op, *q, linear)
    };
    !contacts.is_empty() && contacts.iter().all(|k| pinched(&k.location))
}

/// An operand and its mesh, which tells its inside from its outside.
pub type Body<'a> = (&'a BRep, &'a popkern_mesh::TriMesh);

/// The side of a body's skin an edge grazes it from.
#[derive(Clone, Copy, PartialEq)]
enum Side {
    Inside,
    Outside,
}

/// The side an edge of `edges` passing `q` grazes `skin` from there: within
/// `linear` of it at `q`, farther on one side both ways along the edge.
fn graze((edges, _): Body, skin: Body, q: Point3, linear: f64) -> Option<Side> {
    let (surface, out) = skin_at(skin, q, 2.0 * linear)?;
    // How far a point stands out of the skin.
    let height = |p: Point3| {
        let (u, v) = surface.closest_point(&p)?;
        let n = surface.normal_at(u, v).normalized()?;
        Some((p - surface.point_at(u, v)).dot(&n) * out)
    };
    edges.edges.values().find_map(|e| {
        let curve = e.curve.as_ref()?;
        let at = passes(curve, q, 2.0 * linear)?;
        if height(point(curve, at))?.abs() > linear {
            return None;
        }
        let leaves = |way: f64| {
            let mut step = 1e-6;
            while step < 0.25 {
                let h = height(point(curve, at + way * step))?;
                if h.abs() > linear {
                    return Some(if h > 0.0 { Side::Outside } else { Side::Inside });
                }
                step *= 1.2;
            }
            None
        };
        let (back, on) = (leaves(-1.0)?, leaves(1.0)?);
        (back == on).then_some(on)
    })
}

/// The surface of the face of `skin` within `reach` of `q`, and the sign its
/// normal points out of the body by.
fn skin_at((skin, mesh): Body, q: Point3, reach: f64) -> Option<(SurfaceGeometry, f64)> {
    let side = MeshSide::new(mesh);
    skin.faces.iter().find_map(|(h, f)| {
        let s = &f.surface.as_ref()?.geometry;
        let (u, v) = s.closest_point(&q)?;
        let on = skin.face_uv_trim_containment(h, s, u, v)?;
        let p = s.point_at(u, v);
        if on == FaceUvContainment::Outside || p.distance_to(&q) > reach {
            return None;
        }
        let n = s.normal_at(u, v).normalized()?;
        let size = skin.vertices.values().map(|v| v.position.distance_to(&q));
        let step = 1e-2 * size.fold(0.0, f64::max);
        match (side.inside(p + n * step), side.inside(p - n * step)) {
            (false, true) => Some((s.clone(), 1.0)),
            (true, false) => Some((s.clone(), -1.0)),
            _ => None,
        }
    })
}

/// The point a share `x` along the edge, round and round a closed one.
pub fn point(curve: &CurveOnEdge, x: f64) -> Point3 {
    let of = |x: f64| {
        let t = curve.t_start + (curve.t_end - curve.t_start) * x;
        curve.geometry.point_at(t)
    };
    let closed = of(0.0).distance_to(&of(1.0)) < 1e-9 * of(0.0).distance_to(&of(0.5));
    of(if closed {
        x.rem_euclid(1.0)
    } else {
        x.clamp(0.0, 1.0)
    })
}

/// The share along the edge at which it comes nearest `q`, within `reach`.
pub fn passes(curve: &CurveOnEdge, q: Point3, reach: f64) -> Option<f64> {
    const STATIONS: usize = 512;
    let off = |x: f64| point(curve, x).distance_to(&q);
    let k = (0..=STATIONS).min_by(|&i, &j| {
        let at = |k: usize| off(k as f64 / STATIONS as f64);
        at(i).total_cmp(&at(j))
    })?;
    let (mut mid, mut step) = (k as f64 / STATIONS as f64, 1.0 / STATIONS as f64);
    while step > 1e-15 {
        match [mid - step, mid + step]
            .into_iter()
            .find(|&x| off(x) < off(mid))
        {
            Some(better) => mid = better,
            None => step *= 0.5,
        }
    }
    (off(mid) <= reach).then_some(mid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use popkern_core::geometry::Transform3;
    use popkern_mesh::{TessellationOptions, TriMesh, tessellate};

    /// The side a lying rod's rim, its top `short` of a block's top face,
    /// grazes the block from.
    fn side(short: f64) -> Option<Side> {
        let linear = popkern_core::resolution::linear();
        let block = BRep::unit_cube().expect("a cube");
        let top = 1.0 - short * linear;
        let lie = Transform3::translation(0.5, 0.0, 0.0).compose(&Transform3::rotation_x(1.1));
        let rod = BRep::cylinder(0.2, 0.3)
            .expect("a rod")
            .transform(&lie)
            .expect("turned");
        let highest = |rod: &BRep| {
            let rims = rod.edges.values().filter_map(|e| e.curve.as_ref());
            let places = rims.flat_map(|c| (0..200_000).map(move |k| point(c, f64::from(k) / 2e5)));
            places.max_by(|p, q| p.z.total_cmp(&q.z)).expect("a top")
        };
        let at = highest(&rod);
        let up = Transform3::translation(0.0, 0.5 - at.y, top - at.z);
        let rod = rod.transform(&up).expect("lifted");
        let mesh = |b: &BRep| -> TriMesh {
            tessellate(b, &TessellationOptions::default()).expect("a mesh")
        };
        let (m, n) = (mesh(&rod), mesh(&block));
        let at = Point3::new(at.x, 0.5, 1.0);
        graze((&rod, &m), (&block, &n), at, linear)
    }

    /// A rim up to the resolution short of a face, or past it, grazes it from
    /// inside. One three resolutions short leaves a wall, and one well
    /// through the face crosses it.
    #[test]
    fn only_an_edge_within_the_resolution_grazes() {
        for short in [0.0, 0.6, -0.6] {
            assert!(side(short) == Some(Side::Inside), "{short}");
        }
        for short in [3.0, -3.0, -1e5] {
            assert!(side(short).is_none(), "{short}");
        }
    }
}
