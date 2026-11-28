//! Thin-wall clearance arm of [`crate::max_safe`] (PK-328): non-adjacent
//! face pairs whose trimmed patches approach under the per-face motions.
//!
//! Boundary samples of each face are measured against the other's
//! trimmed patch. A boundary sample lies on an edge, and the skin's
//! edge there is where the offset surfaces of the faces meeting at it
//! intersect, so the sample moves with that edge: the velocity `v` in
//! the span of the faces' normals with `nₖ·v = mₖ` for each (exact for
//! two faces, least squares at a vertex), not with its own face's
//! normal alone; so does its nearest point on the other patch when
//! that lies on the patch's boundary (inside, the faces meeting there
//! are the patch alone and the velocity is its normal's). The closing
//! speed per unit distance is `s = (v_from − v_to)·û`, and the wall
//! closes at `gap/s`.
//!
//! Before, a sample moved with its own face's normal, which under-reads
//! an edge's motion where its other face slows it (a 45° countersink
//! flank's top rim: the flank's normal advances it toward the near
//! wall at 1/√2, the rim of the two offset faces at √2 − 1), and the
//! shield excluding gaps a third face passes near counted the faces
//! meeting at the sample, which dropped the true collision (measured:
//! the bracket's countersink, its rim reaching the side wall at
//! 0.2/√2 = 0.1414 along the top face it meets while the query reported
//! 0.1485, the skin self-intersecting at that maximum once the seeding
//! found the lens). A face meeting at either end is in that end's
//! velocity, so it shields neither.

use popkern_math::hash::FastHashMap as HashMap;
use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, FaceHandle, VertexHandle};

use crate::body_distance::FaceTrimEntry;
use crate::max_safe::OffsetConstraint;
use crate::max_safe_motion::solve3;

/// An end's velocity, the faces meeting there and, on an edge of two,
/// its tangent.
type EndMotion = (Vec3, Vec<usize>, Option<Vec3>);

struct WallFace {
    fh: FaceHandle,
    entry: FaceTrimEntry,
    verts: HashSet<VertexHandle>,
    aabb: (Point3, Point3),
    motion: f64,
}

/// Thin-wall clearance candidates: non-adjacent (no shared vertex)
/// face pairs whose trimmed patches approach under the per-face
/// motions (module doc). Only bounds tighter than the best so far are
/// pushed.
pub(crate) fn thin_wall_candidates(
    brep: &BRep,
    motions: &HashMap<FaceHandle, f64>,
    lin_tol: f64,
    candidates: &mut Vec<(f64, OffsetConstraint)>,
) {
    let walls = wall_faces(brep, motions);
    // Faces sharing a vertex with each: the only ones that can meet at
    // one of its points.
    let neighbours: Vec<Vec<usize>> = (0..walls.len())
        .map(|i| {
            (0..walls.len())
                .filter(|&k| k != i && !walls[k].verts.is_disjoint(&walls[i].verts))
                .collect()
        })
        .collect();
    // Each boundary sample's edge velocity, read once.
    let mut at_samples: Vec<Vec<Option<EndMotion>>> = walls
        .iter()
        .map(|w| vec![None; w.entry.boundary_samples().len()])
        .collect();
    let mut best_wall = f64::INFINITY;
    for i in 0..walls.len() {
        for j in (i + 1)..walls.len() {
            let (a, b) = (&walls[i], &walls[j]);
            if !a.verts.is_disjoint(&b.verts) {
                continue; // adjacent: edge/join machinery owns these
            }
            // Closing speed is at most 2, so a pair whose AABB gap
            // already exceeds twice the best bound cannot improve it.
            if aabb_gap(&a.aabb, &b.aabb) / 2.0 >= best_wall {
                continue;
            }
            for (fi, ti) in [(i, j), (j, i)] {
                let (from, to) = (&walls[fi], &walls[ti]);
                for (idx, p) in from.entry.boundary_samples().iter().enumerate() {
                    let Some(near) = to.entry.nearest(p) else {
                        continue;
                    };
                    if near.distance <= lin_tol * 10.0 {
                        continue; // touching band: not a wall, a contact
                    }
                    let u_hat = (near.point - *p) * (1.0 / near.distance);
                    let n_from = from.entry.boundary_normal(idx);
                    let n_to = to.entry.surface_normal(near.uv);
                    let (Some(n_from), Some(n_to)) = (n_from, n_to) else {
                        continue;
                    };
                    let (v, at_p, t_p) = at_samples[fi][idx]
                        .get_or_insert_with(|| {
                            edge_velocity(&walls, &neighbours[fi], fi, p, n_from, lin_tol)
                        })
                        .clone();
                    let (v_to, at_q, t_q) =
                        edge_velocity(&walls, &neighbours[ti], ti, &near.point, n_to, lin_tol);
                    // Ends sharing two faces are the ends of an edge of
                    // both: its collapse is the edge bound's, refined
                    // for curvature there (a wavy plate's side edge,
                    // read here by its corners' linear motion, bound at
                    // 0.15 where it serves past 0.156).
                    if at_p.iter().filter(|k| at_q.contains(k)).count() >= 2 {
                        continue;
                    }
                    // A real wall collision needs the near side to
                    // ADVANCE along the gap: a raw closing-speed test
                    // is material-blind and reported the two corner
                    // spheres of a convex filleted cube "closing"
                    // THROUGH the solid under outward growth (their
                    // facing flanks drift together at s≈0.74 while
                    // both retreat from the gap segment). An oblique
                    // far face may retreat slower than the near side
                    // advances — that closure is real and stays.
                    let advance = v.dot(&u_hat);
                    if advance <= 1.0e-3 {
                        continue;
                    }
                    let s = closing_speed(v - v_to, u_hat, &[t_p, t_q]);
                    if s <= 1.0e-9 {
                        continue;
                    }
                    let d = near.distance / s;
                    if d >= best_wall {
                        continue; // only the tightest bound is reported
                    }
                    // SHIELD exclusion: a third face passing near the
                    // gap segment owns the geometry there, and the
                    // skins chain through its offset instead of
                    // colliding (the bracket's bore wall below the
                    // countersink, its gap to the top face running
                    // through the flank). A face meeting at either end
                    // is no third face: its offset is in that end's
                    // velocity (the countersink rim's gap runs along
                    // the top face it meets).
                    let mid = *p + (near.point - *p) * 0.5;
                    let shielded = walls.iter().enumerate().any(|(k, w)| {
                        !at_p.contains(&k)
                            && !at_q.contains(&k)
                            && w.entry
                                .distance(&mid)
                                .is_some_and(|sd| sd < near.distance * 0.25)
                    });
                    if shielded {
                        continue;
                    }
                    if popkern_core::trace::trace_enabled("max-safe-offset") {
                        eprintln!(
                            "[maxsafe-wall] {:?}x{:?} gap={:.4} s={:.3} d={:.4} \
                             p=({:.3},{:.3},{:.3}) q=({:.3},{:.3},{:.3})",
                            from.fh,
                            to.fh,
                            near.distance,
                            s,
                            d,
                            p.x,
                            p.y,
                            p.z,
                            near.point.x,
                            near.point.y,
                            near.point.z
                        );
                    }
                    best_wall = d;
                    candidates.push((
                        d,
                        OffsetConstraint::ThinWall {
                            face_a: a.fh,
                            face_b: b.fh,
                        },
                    ));
                }
            }
        }
    }
}

/// The classified faces with a trimmed patch, their boundary vertices
/// (the adjacency exemption) and boundary-sample boxes.
fn wall_faces(brep: &BRep, motions: &HashMap<FaceHandle, f64>) -> Vec<WallFace> {
    let mut face_handles: Vec<FaceHandle> = motions.keys().copied().collect();
    face_handles.sort();
    let mut face_verts: HashMap<FaceHandle, HashSet<VertexHandle>> = HashMap::default();
    for (_, he) in &brep.half_edges {
        if let Some(loop_data) = brep.loops.get(he.loop_) {
            face_verts
                .entry(loop_data.face)
                .or_default()
                .insert(he.origin);
        }
    }
    let mut walls = Vec::new();
    for &fh in &face_handles {
        let Some(entry) = FaceTrimEntry::build(brep, fh) else {
            continue;
        };
        let samples = entry.boundary_samples();
        let Some(&first) = samples.first() else {
            continue;
        };
        let (mut lo, mut hi) = (first, first);
        for p in samples {
            lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        walls.push(WallFace {
            fh,
            entry,
            verts: face_verts.get(&fh).cloned().unwrap_or_default(),
            aabb: (lo, hi),
            motion: motions[&fh],
        });
    }
    walls
}

fn aabb_gap(a: &(Point3, Point3), b: &(Point3, Point3)) -> f64 {
    let dx = (b.0.x - a.1.x).max(a.0.x - b.1.x).max(0.0);
    let dy = (b.0.y - a.1.y).max(a.0.y - b.1.y).max(0.0);
    let dz = (b.0.z - a.1.z).max(a.0.z - b.1.z).max(0.0);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// The velocity of the skin through the point `p` of face `walls[fi]`
/// (normal `n_from` there): `v` in the span of the normals of
/// the faces meeting at `p` (the face itself and each face sharing a
/// vertex with it whose patch passes within ten tolerances of `p`) with
/// `nₖ·v = mₖ`, with the indices of those faces (`fi` first) and, when
/// `p` lies on an edge of two faces, the edge's unit tangent. Two
/// faces solve exactly; more (a vertex) by least squares; faces
/// tangent there, or a singular system, move with the face's own
/// normal.
fn edge_velocity(
    walls: &[WallFace],
    neighbours: &[usize],
    fi: usize,
    p: &Point3,
    n_from: Vec3,
    lin_tol: f64,
) -> EndMotion {
    let from = &walls[fi];
    let own = n_from * from.motion;
    let mut rows: Vec<(Vec3, f64)> = vec![(n_from, from.motion)];
    let mut meeting = vec![fi];
    for &k in neighbours {
        let w = &walls[k];
        let Some(near) = w.entry.nearest(p) else {
            continue;
        };
        if near.distance > lin_tol * 10.0 {
            continue;
        }
        let Some(n) = w.entry.surface_normal(near.uv) else {
            continue;
        };
        // A face tangent to one already held adds no constraint.
        meeting.push(k);
        if rows.iter().all(|(r, _)| r.dot(&n).abs() < 1.0 - 1.0e-6) {
            rows.push((n, w.motion));
        }
    }
    let tangent = match rows.as_slice() {
        [(n1, _), (n2, _)] => {
            let t = n1.cross(n2);
            let len = t.length();
            (len > 1.0e-9).then(|| t * (1.0 / len))
        }
        _ => None,
    };
    let v = match rows.as_slice() {
        [_] => own,
        [(n1, m1), (n2, m2)] => {
            let c = n1.dot(n2);
            let det = 1.0 - c * c;
            let a = (m1 - c * m2) / det;
            let b = (m2 - c * m1) / det;
            *n1 * a + *n2 * b
        }
        _ => {
            let mut ata = [[0.0; 3]; 3];
            let mut atb = [0.0; 3];
            for (n, m) in &rows {
                let n = [n.x, n.y, n.z];
                for r in 0..3 {
                    atb[r] += n[r] * m;
                    for c in 0..3 {
                        ata[r][c] += n[r] * n[c];
                    }
                }
            }
            solve3(&ata, &atb).unwrap_or(own)
        }
    };
    (v, meeting, tangent)
}

/// The rate the gap along `u_hat` closes at under the relative velocity
/// `w`, less its components along the edges either end lies on: an end
/// on an edge is one sample of it and the nearest pair slides along the
/// edge, so motion along it closes no wall (an L-section's inner corner
/// sliding along the opposite wall's rim read closing at 2.18 against
/// the true 2 and bound the query at 0.189 against 0.2).
fn closing_speed(w: Vec3, u_hat: Vec3, tangents: &[Option<Vec3>]) -> f64 {
    let mut basis: Vec<Vec3> = Vec::new();
    for t in tangents.iter().flatten() {
        let mut t = *t;
        for b in &basis {
            t = t - *b * t.dot(b);
        }
        let len = t.length();
        if len > 1.0e-6 {
            basis.push(t * (1.0 / len));
        }
    }
    let mut w = w;
    for b in &basis {
        w = w - *b * w.dot(b);
    }
    w.dot(&u_hat)
}

#[cfg(test)]
#[path = "max_safe_wall_tests.rs"]
mod tests;
