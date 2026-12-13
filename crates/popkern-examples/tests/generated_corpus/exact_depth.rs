//! How deep one operand's boundary lies on the wrong side of the other's
//! about a scene's contact, read on the exact surfaces.

use popkern_core::geometry::Point3;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::topology::BRep;
use popkern_core::validation::FaceUvContainment;
use popkern_mesh::TriMesh;

use super::distance::{Grid, inside};

/// Points a side of each triangle is divided into.
const DIVISIONS: usize = 6;

/// The greatest depth, over the points of either body's boundary within
/// `ball` of the contact, at which one lies on the side of the other it
/// must not: B's points inside A for an external touch, outside it for an
/// internal one (`contained`), and A's inside B for an external one. Zero
/// when none does. Read on the surfaces within `reach` (some chord heights
/// of the meshes).
pub fn deepest_about(
    (a, a_mesh): (&BRep, &TriMesh),
    (b, b_mesh): (&BRep, &TriMesh),
    (c, r, reach): (Point3, f64, f64),
    contained: bool,
) -> f64 {
    let wrong = if contained { 1.0 } else { -1.0 };
    let of_b = deepest((b, b_mesh), (a, a_mesh), (c, r, reach), wrong);
    if contained {
        of_b
    } else {
        of_b.max(deepest((a, a_mesh), (b, b_mesh), (c, r, reach), wrong))
    }
}

/// The greatest `wrong`-signed distance of `of`'s boundary points from
/// `to`'s faces (positive outside its material).
fn deepest(
    (of, mesh): (&BRep, &TriMesh),
    (to, to_mesh): (&BRep, &TriMesh),
    (c, r, reach): (Point3, f64, f64),
    wrong: f64,
) -> f64 {
    let mut worst = 0.0_f64;
    // Only points near the other mesh are read on the surfaces: `check`
    // decides the rest on the meshes.
    let grid = Grid::new(to_mesh, 2.0 * reach);
    for t in &mesh.triangles {
        let [p, q, s] = t.map(|i| mesh.vertices[i].position);
        let span = p
            .distance_to(&q)
            .max(q.distance_to(&s))
            .max(s.distance_to(&p));
        if p.distance_to(&c) > r + span {
            continue;
        }
        for i in 0..=DIVISIONS {
            for j in 0..=DIVISIONS - i {
                let (x, y) = (i as f64 / DIVISIONS as f64, j as f64 / DIVISIONS as f64);
                let m = p + (q - p) * x + (s - p) * y;
                if m.distance_to(&c) > r {
                    continue;
                }
                if grid.distance_within(m, reach).is_none() {
                    continue;
                }
                let Some((m, _)) = foot(of, m, reach) else {
                    continue;
                };
                let Some((_, d)) = foot(to, m, reach) else {
                    continue;
                };
                // Past the meshes' own error they must agree: where the
                // nearest place on `to` is an edge, the foot is another
                // face's and its side is not `to`'s.
                let seen = d.abs() < 0.5 * reach || inside(to_mesh, m) == (d < 0.0);
                if seen {
                    worst = worst.max(d * wrong);
                }
            }
        }
    }
    worst
}

/// The nearest point to `p`, within `reach`, on a face of `body` inside
/// its trim, and how far `p` stands from it along the face's outward
/// normal.
fn foot(body: &BRep, p: Point3, reach: f64) -> Option<(Point3, f64)> {
    let mut best: Option<(Point3, f64)> = None;
    for (fh, f) in body.faces.iter() {
        let Some(s) = f.surface.as_ref() else {
            continue;
        };
        let Some((u, v)) = s.geometry.closest_point(&p) else {
            continue;
        };
        let q = s.geometry.point_at(u, v);
        let d = q.distance_to(&p);
        if d > reach || best.is_some_and(|(_, b)| b.abs() <= d) {
            continue;
        }
        // Strictly inside: the trim's boundary band is ten tolerances wide,
        // and a point past a rim read as on it stood 5e-6 in the other body.
        if !matches!(
            body.face_uv_trim_containment(fh, &s.geometry, u, v),
            Some(FaceUvContainment::Interior)
        ) {
            continue;
        }
        let Some(sense) = body.component_material_sense(fh) else {
            continue;
        };
        let Some(n) = s.folded_normal(u, v) else {
            continue;
        };
        let out = (p - q).dot(&n) * sense.outward_multiplier();
        best = Some((q, out));
    }
    best
}
