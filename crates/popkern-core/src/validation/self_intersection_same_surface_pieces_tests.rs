use crate::error::ValidationError;
use crate::geometry::Point3;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, VertexHandle};

/// A bow-tie prism with each cap's corner at (1, 1) made one vertex and
/// the caps parted at it (`split_faces_at_pinches`): each cap is two
/// triangles on one plane meeting at the vertex.
fn parted_bow_tie_prism() -> BRep {
    let ring = |z: f64| {
        vec![
            Point3::new(0.0, 0.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(2.0, 0.0, z),
            Point3::new(2.0, 2.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(0.0, 2.0, z),
        ]
    };
    let mut b =
        BRep::polygon_frustum(&ring(0.0), &ring(1.0), Tolerance::default()).expect("bow-tie prism");
    for z in [0.0, 1.0] {
        let at = Point3::new(1.0, 1.0, z);
        let pair: Vec<VertexHandle> = b
            .vertices
            .iter()
            .filter(|(_, v)| v.position.distance_to(&at) < 1e-12)
            .map(|(h, _)| h)
            .collect();
        let [keep, gone] = pair[..] else {
            panic!("two corners at {at:?}: {pair:?}");
        };
        b.glue_vertices(keep, gone).expect("glues");
    }
    assert_eq!(b.split_faces_at_pinches(), 2);
    b
}

/// The two pieces of the top cap: faces on one geometry whose outer
/// loops lie at z = 1.
fn top_pieces(b: &BRep) -> (FaceHandle, FaceHandle) {
    let top: Vec<FaceHandle> = b
        .faces
        .keys()
        .filter(|&f| {
            b.face_outer_loop_positions(f)
                .iter()
                .all(|p| (p.z - 1.0).abs() < 1e-12)
        })
        .collect();
    let [a, c] = top[..] else {
        panic!("two top pieces: {top:?}");
    };
    (a, c)
}

/// The pieces' uv boxes overlap (both reach the vertex), so the box
/// exemption cannot clear them; their trims are apart in the chart. On
/// a plane the solver also clears them; the failing state is free-form
/// (a NURBS ball face's pieces read coincident everywhere, pinned on
/// tier scene 11037 in `generated_corpus_found/pinch_faces.rs`).
#[test]
fn pieces_of_a_parted_face_are_not_a_self_intersection() {
    let b = parted_bow_tie_prism();
    let (a, c) = top_pieces(&b);
    let surface = b.faces[a].surface.as_ref().expect("plane").geometry.clone();
    assert!(b.same_chart_outer_domains_apart(a, c, &surface));
    if let Err(ValidationError::SelfIntersection { face_a, face_b, .. }) =
        b.validate_self_intersection_among(&[a, c])
    {
        panic!("pieces {face_a:?} and {face_b:?} reported intersecting");
    }
}

/// The overlap control: a face against itself (its trim over its own)
/// is not apart, so a genuinely folded pair still gets the full check.
#[test]
fn a_face_over_itself_is_not_apart() {
    let b = parted_bow_tie_prism();
    let (a, _) = top_pieces(&b);
    let surface = b.faces[a].surface.as_ref().expect("plane").geometry.clone();
    assert!(!b.same_chart_outer_domains_apart(a, a, &surface));
}

/// The scans the index replaced, kept as the reference: every segment
/// read for every query.
mod brute {
    use super::super::{Uv, extent, orient, segment_distance, signed_area};

    pub fn polygons_cross(p: &[Uv], q: &[Uv], margin: f64) -> bool {
        let seg = |s: &[Uv], i: usize| (s[i], s[(i + 1) % s.len()]);
        (0..p.len()).any(|i| {
            let (a, b) = seg(p, i);
            let lab = ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
            (0..q.len()).any(|j| {
                let (c, d) = seg(q, j);
                let lcd = ((d.0 - c.0).powi(2) + (d.1 - c.1).powi(2)).sqrt();
                let (o1, o2) = (orient(a, b, c), orient(a, b, d));
                let (o3, o4) = (orient(c, d, a), orient(c, d, b));
                let apart = |x: f64, len: f64| x.abs() > margin * len.max(f64::MIN_POSITIVE);
                apart(o1, lab)
                    && apart(o2, lab)
                    && apart(o3, lcd)
                    && apart(o4, lcd)
                    && (o1 > 0.0) != (o2 > 0.0)
                    && (o3 > 0.0) != (o4 > 0.0)
            })
        })
    }

    pub fn winding(p: &[Uv], m: Uv) -> i32 {
        let mut w = 0;
        for i in 0..p.len() {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            if a.1 <= m.1 {
                if b.1 > m.1 && orient(a, b, m) > 0.0 {
                    w += 1;
                }
            } else if b.1 <= m.1 && orient(a, b, m) < 0.0 {
                w -= 1;
            }
        }
        w
    }

    fn strictly_in(p: &[Uv], m: Uv, margin: f64) -> bool {
        let d = (0..p.len())
            .map(|i| segment_distance((p[i], p[(i + 1) % p.len()]), m))
            .fold(f64::MAX, f64::min);
        winding(p, m) != 0 && d > margin
    }

    pub fn holds_strictly(p: &[Uv], q: &[Uv], margin: f64) -> bool {
        let inward = if signed_area(q) >= 0.0 { 1.0 } else { -1.0 };
        let step = (1.0e-4 * extent(q)).max(10.0 * margin);
        (0..q.len()).any(|i| {
            let (c, d) = (q[i], q[(i + 1) % q.len()]);
            let m = ((c.0 + d.0) * 0.5, (c.1 + d.1) * 0.5);
            let len = ((d.0 - c.0).powi(2) + (d.1 - c.1).powi(2)).sqrt();
            if strictly_in(p, m, margin) {
                return true;
            }
            if len <= 0.0 {
                return false;
            }
            let n = (-(d.1 - c.1) / len * inward, (d.0 - c.0) / len * inward);
            let w = (m.0 + n.0 * step, m.1 + n.1 * step);
            strictly_in(q, w, margin) && strictly_in(p, w, margin)
        })
    }
}

/// A star-shaped random polygon about `c`: `n` points at increasing
/// angles, radii in `[r/2, r]`, some snapped to a coarse lattice so
/// segments of different polygons coincide, touch and share ends.
fn star(seed: &mut u64, c: super::Uv, r: f64, n: usize, lattice: bool) -> Vec<super::Uv> {
    let mut next = || {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|i| {
            let t = std::f64::consts::TAU * (i as f64 + 0.8 * next()) / n as f64;
            let rr = r * (0.5 + 0.5 * next());
            let q = (c.0 + rr * t.cos(), c.1 + rr * t.sin());
            if lattice && next() < 0.5 {
                ((q.0 * 4.0).round() / 4.0, (q.1 * 4.0).round() / 4.0)
            } else {
                q
            }
        })
        .collect()
}

/// Negative control for the index: the indexed crossing, winding and
/// holding tests answer exactly as the full scans on random polygon
/// pairs apart, touching, overlapping and nested, both windings, with
/// points outside the polygon's box queried too. Checked by mutation:
/// queries skipping the grid's last row, or bands holding half their
/// segments, fail it; the margin box is held by the inset-rectangle
/// test below.
#[test]
fn the_indexed_tests_answer_as_the_full_scans() {
    use super::uv_segment_index::IndexedPolygon;
    let mut seed = 7u64;
    let (mut crossed, mut held, mut apart) = (0, 0, 0);
    for k in 0..600 {
        let n = [3, 4, 7, 20, 90][k % 5];
        let lattice = k % 3 == 0;
        let mut p = star(&mut seed, (0.0, 0.0), 1.0, n, lattice);
        let dx = [0.0, 0.3, 1.0, 1.5, 2.5, 0.05][k % 6];
        let scale = [1.0, 0.2, 1.0, 0.9][k % 4];
        let mut q = star(&mut seed, (dx, 0.1 * dx), scale, [5, 33, 8][k % 3], lattice);
        if k % 2 == 1 {
            q.reverse();
        }
        if k % 7 == 0 {
            p = q.iter().rev().copied().collect();
        }
        let margin = [1.0e-9, 1.0e-3, 0.02][k % 3];
        let (ip, iq) = (IndexedPolygon::new(&p), IndexedPolygon::new(&q));
        let c = super::polygons_cross(&ip, &iq, margin);
        assert_eq!(c, brute::polygons_cross(&p, &q, margin), "cross, case {k}");
        for (a, b, ia, ib) in [(&p, &q, &ip, &iq), (&q, &p, &iq, &ip)] {
            let h = super::holds_strictly(ia, ib, margin);
            assert_eq!(h, brute::holds_strictly(a, b, margin), "holds, case {k}");
            held += usize::from(h);
        }
        for m in q.iter().chain(&[(3.0, 3.0), (-2.0, 0.0), (0.0, 0.0)]) {
            assert_eq!(
                super::winding(&ip, *m),
                brute::winding(&p, *m),
                "winding, case {k}"
            );
        }
        crossed += usize::from(c);
        apart += usize::from(!c && !super::holds_strictly(&ip, &iq, margin));
    }
    // Every kind of answer was exercised.
    assert!(
        crossed > 50 && held > 50 && apart > 50,
        "{crossed} {held} {apart}"
    );
}

/// A rectangle inset in another by half the margin: each of its edge
/// midpoints lies within the margin of the outer boundary but off every
/// outer segment's box (the sides are axis-aligned, their boxes flat),
/// so it is not held strictly. Reading only the cells holding the point
/// itself, not the box twice the margin about it, says held (checked by
/// setting that box to the point).
#[test]
fn a_point_within_the_margin_beside_a_flat_segment_is_on_the_boundary() {
    use super::uv_segment_index::IndexedPolygon;
    let margin = 0.02;
    // Each side cut in 250, so the grid's cells (about 0.001 high on a
    // rectangle 0.03 high) are finer than the margin, and every sample
    // of the inset one lies within the margin of the outer boundary.
    let rect = |d: f64| {
        let corners = [(d, d), (4.0 - d, d), (4.0 - d, 0.03 - d), (d, 0.03 - d)];
        (0..4)
            .flat_map(|s| {
                let (a, b) = (corners[s], corners[(s + 1) % 4]);
                (0..250).map(move |i| {
                    let t = i as f64 / 250.0;
                    (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1))
                })
            })
            .collect::<Vec<_>>()
    };
    let (outer, inner) = (rect(0.0), rect(0.5 * margin));
    let (io, ii) = (IndexedPolygon::new(&outer), IndexedPolygon::new(&inner));
    let brute = brute::holds_strictly(&outer, &inner, margin);
    assert!(!brute, "the inset rectangle lies on the margin");
    assert_eq!(super::holds_strictly(&io, &ii, margin), brute);
    // The witnesses a ten-thousandth inside hold: the answer is "held",
    // decided by them and not by the midpoints on the margin.
    let tight = rect(0.5e-9);
    let it = IndexedPolygon::new(&tight);
    assert_eq!(
        super::holds_strictly(&io, &it, 1.0e-9),
        brute::holds_strictly(&outer, &tight, 1.0e-9)
    );
}
