//! Conforming angular refinement of a boundary-first face mesh — the
//! enforcement arm of [`crate::TessellationOptions::max_facet_angle`].
//!
//! Every boundary-first builder (Delaunay lattice, ruled strip,
//! revolution, Gregory patches) sizes its interior by its own local
//! rule, and none of them can promise a per-triangle normal bound:
//! the Delaunay clearance band and protecting disks evacuate lattice
//! points next to the boundary, so the triangles that bridge the
//! boundary to the first surviving row span one to several cells
//! (measured before this pass: torus rounds 20–43°, setback fillet
//! strips 35° as boundary-only rail-to-rail chords, sphere caps 25°,
//! against a 12° bound).
//!
//! The pass is path-independent: while a triangle's vertex normals
//! spread past the bound, or one of its chords shows a foot error past
//! the bound's foot share ([`crate::facet_angle::chord_foot_error`]),
//! bisect its longest INTERIOR edge at the
//! chart midpoint (evaluated on the surface) and split both incident
//! triangles. Boundary edges are never split — they carry the
//! canonical edge samples both neighbouring faces share (already
//! angle-bounded by the edge sampler), so watertightness holds by
//! construction. Guards: a chart-singular vertex (pole, collapsed
//! edge — its normal direction is undefined) does not vote on spread;
//! a midpoint whose surface image leaves the edge's chord
//! neighbourhood (a fold across a chart singularity) marks the edge
//! unsplittable instead of inserting it; a triangle budget bounds the
//! work. Triangles left over the bound after the pass are boundary-
//! limited or guard-limited, never silently dropped.

use popkern_math::PortableMath;
use popkern_math::hash::FastHashMap as HashMap;
use std::cell::RefCell;

use popkern_core::geometry::chart::ChartDescriptor;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{Point3, Vec3};

use crate::flat_cap::flat_cap_base;
use crate::mesh::{FaceMesh, MeshVertex};
use crate::shading_contract::{row_shading_bound, row_shading_error};
use crate::vertex_normal::{limit_normal, singular_without_unique_normal};

/// Growth budget: the refined mesh may hold at most this many times
/// the input triangle count (plus a floor for tiny inputs).
const GROWTH_FACTOR: usize = 16;
const GROWTH_FLOOR: usize = 4096;

/// Halvings of a seam band facet at most under the shading contract
/// (its row narrows to a sixteenth). Near a vanishing strip end no row
/// height keeps the bound, and unbounded halving there spent the whole
/// growth budget before the cube's rail needles were reached (PK-914).
/// Three halvings left pentagon5_variable's worst seam at 5.1e-3 per
/// pixel; four bring it to 3.5e-3.
const SEAM_ROW_HALVINGS: u8 = 4;

fn angle_between(a: Vec3, b: Vec3) -> f64 {
    let (la, lb) = (a.length(), b.length());
    if la < 1e-300 || lb < 1e-300 {
        return 0.0;
    }
    (a.dot(&b) / (la * lb)).clamp(-1.0, 1.0).pacos()
}

/// Refine `mesh` in place until every triangle's vertex-normal spread
/// is within `max_angle` radians, or no admissible interior split
/// remains, or the growth budget is spent.
pub(crate) fn refine_face_mesh(
    mesh: &mut FaceMesh,
    surface: &SurfaceGeometry,
    chart: &ChartDescriptor,
    max_angle: f64,
) {
    let all: Vec<usize> = (0..mesh.triangles.len()).collect();
    refine_face_mesh_from(mesh, surface, chart, max_angle, &all);
}

/// [`refine_face_mesh`] starting from the triangles `seeds` only:
/// after crease flips, only the flipped triangles can have left the
/// bound, and re-checking the rest re-measured every chord-foot error
/// of a 35k-triangle coil tube for nothing.
pub(crate) fn refine_face_mesh_from(
    mesh: &mut FaceMesh,
    surface: &SurfaceGeometry,
    chart: &ChartDescriptor,
    max_angle: f64,
    seeds: &[usize],
) {
    refine(mesh, surface, chart, max_angle, seeds, None);
}

/// Refine `mesh` in place until every needle row in its seam band
/// keeps the shading contract ([`crate::shading_contract`]) under the
/// angular bound `max_angle`, or no admissible interior split remains,
/// or the growth budget is spent. The seam band is the facets standing
/// on the face boundary and every facet split from one, each halved at
/// most [`SEAM_ROW_HALVINGS`] times. The zebra reads a seam over a
/// few pixels on either side, so the rows behind the first matter as
/// much as the first. Splits follow the angular pass's longest-edge
/// rule, so a needle bisects across its row: its long edges carry the
/// row's normal turn. Returns the band facets left outside the
/// contract (halving-capped, boundary-limited or out of budget).
pub(crate) fn refine_face_shading(
    mesh: &mut FaceMesh,
    surface: &SurfaceGeometry,
    chart: &ChartDescriptor,
    max_angle: f64,
    chord_height: f64,
) -> usize {
    let seam = SeamShading {
        bound: row_shading_bound(max_angle),
        chord_height,
    };
    // The seam band: the facets standing on the face boundary (depth
    // 1), and every facet split from one (one deeper per split).
    let uses = edge_use(mesh);
    let mut band: Vec<u8> = mesh
        .triangles
        .iter()
        .map(|t| u8::from((0..3).any(|k| uses.get(&edge_key(t[k], t[(k + 1) % 3])) == Some(&1))))
        .collect();
    let over = |mesh: &FaceMesh, band: &[u8]| -> Vec<usize> {
        (0..mesh.triangles.len())
            .filter(|&t| over_seam_bound(mesh, (surface, chart), t, band, seam))
            .collect()
    };
    let seeds = over(mesh, &band);
    if !seeds.is_empty() {
        refine(
            mesh,
            surface,
            chart,
            max_angle,
            &seeds,
            Some((seam, &mut band)),
        );
    }
    over(mesh, &band).len()
}

fn edge_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Whether facet `t` lies in the seam band, may still be halved, and
/// breaks the contract.
fn over_seam_bound(
    mesh: &FaceMesh,
    surface: (&SurfaceGeometry, &ChartDescriptor),
    t: usize,
    band: &[u8],
    seam: SeamShading,
) -> bool {
    let depth = band.get(t).copied().unwrap_or(0);
    (1..=SEAM_ROW_HALVINGS).contains(&depth)
        && row_error(mesh, surface, t, seam.chord_height) > seam.bound
}

/// How many triangles of `mesh` use each edge.
fn edge_use(mesh: &FaceMesh) -> HashMap<(usize, usize), usize> {
    let mut uses = HashMap::default();
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses
}

/// The largest row shading error of facet `t` over its edges as the
/// row's base (zero when no edge makes it a measurable needle).
fn row_error(
    mesh: &FaceMesh,
    surface: (&SurfaceGeometry, &ChartDescriptor),
    t: usize,
    chord_height: f64,
) -> f64 {
    let tri = mesh.triangles[t];
    (0..3)
        .filter_map(|k| {
            let v = |i: usize| &mesh.vertices[tri[(k + i) % 3]];
            row_shading_error(surface, v(0), v(1), v(2), chord_height)
        })
        .fold(0.0, f64::max)
}

/// The shading contract a refinement holds the seam band to.
#[derive(Debug, Clone, Copy)]
struct SeamShading {
    /// The largest row shading error kept (radians).
    bound: f64,
    /// The display's chord height, which sets the thinnest row held.
    chord_height: f64,
}

/// The refinement core: under `seam` (with the band's halving depths)
/// a triangle is over the bound when it is a band facet whose row
/// shading error passes the contract's, otherwise when an edge's
/// normal angle passes `max_angle`.
fn refine(
    mesh: &mut FaceMesh,
    surface: &SurfaceGeometry,
    chart: &ChartDescriptor,
    max_angle: f64,
    seeds: &[usize],
    mut seam: Option<(SeamShading, &mut Vec<u8>)>,
) {
    if mesh.triangles.is_empty() || matches!(surface, SurfaceGeometry::Plane { .. }) {
        return;
    }
    // The stored normals already carry the face's facing; recover the
    // sign once so inserted vertices match it.
    let sign = mesh
        .vertices
        .iter()
        .find_map(|v| {
            let n = surface.normal_at(v.uv.0, v.uv.1);
            let d = n.dot(&v.normal);
            (d.abs() > (1e-6 * popkern_core::tuned_scale().powi(2))).then_some(if d > 0.0 {
                1.0
            } else {
                -1.0
            })
        })
        .unwrap_or(1.0);
    let mut singular: Vec<bool> = mesh
        .vertices
        .iter()
        .map(|v| singular_without_unique_normal(chart, &v.position))
        .collect();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut edge_tris: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for (ti, t) in mesh.triangles.iter().enumerate() {
        for k in 0..3 {
            edge_tris
                .entry(key(t[k], t[(k + 1) % 3]))
                .or_default()
                .push(ti);
        }
    }
    let budget = (mesh.triangles.len() * GROWTH_FACTOR).max(GROWTH_FLOOR);
    let mut unsplittable: popkern_math::hash::FastHashSet<(usize, usize)> = Default::default();
    // Longest admissible interior edge of a triangle (3D length).
    // Edge measure for longest-edge selection: normal angle first (the
    // GAUSS-MAP metric the bound lives in), 3D length to break ties.
    // Plain 3D length refines the wrong direction on anisotropic
    // surfaces: a small-minor-radius torus round's violating edges run
    // across the short minor arc, and longest-edge bisection spent the
    // whole budget halving long azimuthal edges whose normals barely
    // differ (measured: revolved_knob rounds budget-capped at 16x with
    // 43° triangles left). Along rulings the angle is ~0, so those
    // edges split only when LEPP forces them — anisotropic by design.
    //
    // An edge's normal angle is its vertex-normal spread or its chord-
    // foot error in the bound's units, whichever is larger (PK-587):
    // spread cannot see a chord that crosses iso-lines, and the edge
    // to bisect is the one carrying the error. Foot errors are cached
    // per edge (vertices never move, so an edge's value is final).
    let foot_cache: RefCell<HashMap<(usize, usize), f64>> = RefCell::new(HashMap::default());
    let edge_angle = |mesh: &FaceMesh, singular: &[bool], a: usize, b: usize| -> f64 {
        if singular[a] || singular[b] {
            return 0.0;
        }
        let (va, vb) = (&mesh.vertices[a], &mesh.vertices[b]);
        let spread = angle_between(va.normal, vb.normal);
        let e = key(a, b);
        if let Some(&foot) = foot_cache.borrow().get(&e) {
            return spread.max(foot);
        }
        // The chord's foot seed, interpolated in a regular chart (no
        // foot where the pole projection's inverse fails: the spread
        // still bounds the edge).
        let foot = popkern_core::geometry::chart::ops::interpolate(
            chart,
            surface,
            (va.uv, va.position),
            (vb.uv, vb.position),
            0.5,
        )
        .ok()
        .and_then(|(uv_mid, _)| {
            crate::facet_angle::chord_foot_error(
                (surface, chart),
                uv_mid,
                (va.position, vb.position),
                (va.normal, vb.normal),
            )
        })
        .map_or(0.0, |x| x / crate::facet_angle::FOOT_SHARE);
        foot_cache.borrow_mut().insert(e, foot);
        spread.max(foot)
    };
    let measure = |mesh: &FaceMesh, singular: &[bool], a: usize, b: usize| -> (f64, f64) {
        let angle = edge_angle(mesh, singular, a, b);
        (
            angle,
            mesh.vertices[a]
                .position
                .distance_to(&mesh.vertices[b].position),
        )
    };
    let exceeds = |x: (f64, f64), y: (f64, f64)| -> bool {
        let tie = 1e-9 * x.0.max(y.0) + 1e-12;
        if (x.0 - y.0).abs() > tie {
            x.0 > y.0
        } else {
            x.1 > y.1 * (1.0 + 1e-12)
        }
    };
    let longest = |mesh: &FaceMesh,
                   singular: &[bool],
                   edge_tris: &HashMap<(usize, usize), Vec<usize>>,
                   unsplittable: &popkern_math::hash::FastHashSet<(usize, usize)>,
                   t: [usize; 3]|
     -> Option<((usize, usize), (f64, f64))> {
        let mut best: Option<((usize, usize), (f64, f64))> = None;
        let base = flat_cap_base(t.map(|i| mesh.vertices[i].position));
        for k in 0..3 {
            if base.is_some_and(|base| k != base) {
                continue;
            }
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let e = key(a, b);
            if unsplittable.contains(&e) || edge_tris.get(&e).is_none_or(|v| v.len() != 2) {
                continue;
            }
            let m = measure(mesh, singular, a, b);
            if best.is_none_or(|(_, l)| exceeds(m, l)) {
                best = Some((e, m));
            }
        }
        best
    };
    // Rivara longest-edge propagation (LEPP): a split edge must be
    // the longest edge of BOTH its triangles, or the neighbour is
    // bisected across a short edge and repeated rounds degenerate it
    // (measured: collinear zero-area triangles after ~90 splits on an
    // anisotropic cylinder chart). A triangle whose chosen edge is not
    // its neighbour's longest first FORCES the neighbour's own
    // longest-edge split; lengths grow strictly along the path, so it
    // terminates.
    let mut queue: Vec<(usize, bool)> = seeds
        .iter()
        .filter(|&&t| t < mesh.triangles.len())
        .map(|&t| (t, false))
        .collect();
    while let Some((ti, forced)) = queue.pop() {
        if mesh.triangles.len() + 2 > budget {
            break;
        }
        let t = mesh.triangles[ti];
        if let Some((seam, band)) = seam.as_ref() {
            // A seam shading violation belongs to the facet, not an
            // edge: splitting either long edge narrows its row.
            if !forced && !over_seam_bound(mesh, (surface, chart), ti, band, *seam) {
                continue;
            }
        } else if !forced {
            // Over-bound pairs of this triangle, classified by whether
            // their edge can be split. A triangle is refined only when
            // it has violations AND every one of them is splittable:
            // an over-bound BOUNDARY (or guarded) edge can never be
            // fixed from inside, and splitting the triangle's other
            // edges only fans ever-thinner slivers onto it (measured:
            // an interior vertex driven to v = 1 - 1e-16 against a 90°
            // boundary edge until the budget ran out).
            let mut violations = 0usize;
            let mut limited = false;
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if edge_angle(mesh, &singular, a, b) <= max_angle {
                    continue;
                }
                violations += 1;
                let e = key(a, b);
                if unsplittable.contains(&e) || edge_tris.get(&e).is_none_or(|v| v.len() != 2) {
                    limited = true;
                }
            }
            if violations == 0 || limited {
                continue;
            }
        }
        let Some(((a, b), edge_measure)) = longest(mesh, &singular, &edge_tris, &unsplittable, t)
        else {
            continue; // boundary- or guard-limited
        };
        let neighbour = edge_tris
            .get(&(a, b))
            .and_then(|v| v.iter().copied().find(|&x| x != ti));
        if let Some(tn) = neighbour
            && let Some((en, measure_n)) = longest(
                mesh,
                &singular,
                &edge_tris,
                &unsplittable,
                mesh.triangles[tn],
            )
            && en != (a, b)
            && exceeds(measure_n, edge_measure)
        {
            queue.push((ti, forced));
            queue.push((tn, true));
            continue;
        }
        let len = edge_measure.1;
        let (va, vb) = (&mesh.vertices[a], &mesh.vertices[b]);
        // The split point, interpolated in a regular chart (the chart
        // service): beside a pole in its projection, where the pole's
        // own collapsed coordinate is arbitrary and a face-chart
        // midpoint lands on a foreign meridian; elsewhere the face-chart
        // midpoint, unchanged.
        let Ok((uv, position)) = popkern_core::geometry::chart::ops::interpolate(
            chart,
            surface,
            (va.uv, va.position),
            (vb.uv, vb.position),
            0.5,
        ) else {
            unsplittable.insert((a, b));
            queue.push((ti, forced));
            continue;
        };
        let chord_mid = Point3::new(
            0.5 * (va.position.x + vb.position.x),
            0.5 * (va.position.y + vb.position.y),
            0.5 * (va.position.z + vb.position.z),
        );
        // Fold guard: the true midpoint of a sub-facet chord sits
        // within about half the chord of it; an image farther away
        // crossed a chart singularity or seam. The shading pass asks
        // for a true bisection, within a quarter of the chord: near a
        // degenerate corner the chart midpoint barely moves the
        // surface, and it re-split one row thousands of times without
        // narrowing it (PK-914).
        let unit_normal = limit_normal(chart, surface, uv, position);
        let fold = if seam.is_some() { 0.25 } else { 0.5 };
        let splits = position.distance_to(&chord_mid) <= fold * len;
        let Some(n) = unit_normal.filter(|_| splits) else {
            unsplittable.insert((a, b));
            queue.push((ti, forced));
            continue;
        };
        let normal = Vec3::new(sign * n.x, sign * n.y, sign * n.z);
        let m = mesh.vertices.len();
        mesh.vertices.push(MeshVertex {
            position,
            normal,
            uv,
        });
        singular.push(false);
        let incident = edge_tris.remove(&(a, b)).unwrap_or_default();
        for &tj in &incident {
            let tri = mesh.triangles[tj];
            // Rotate so the split edge is (tri[0], tri[1]) in the
            // triangle's own winding, then halve it.
            let Some(r) = (0..3).find(|&k| key(tri[k], tri[(k + 1) % 3]) == (a, b)) else {
                continue; // unreachable: edge_tris lists only incident triangles
            };
            let (p, q, c) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
            let new_index = mesh.triangles.len();
            mesh.triangles[tj] = [p, m, c];
            mesh.triangles.push([m, q, c]);
            if let Some((_, band)) = seam.as_mut() {
                let depth = band[tj];
                let child = if depth == 0 {
                    0
                } else {
                    depth.saturating_add(1)
                };
                band[tj] = child;
                band.push(child);
            }
            // Edge bookkeeping: (p,m) and (m,c) belong to tj; (m,q)
            // and (m,c) to the new triangle; (q,c) moves from tj to
            // the new triangle.
            edge_tris.entry(key(p, m)).or_default().push(tj);
            edge_tris.entry(key(m, q)).or_default().push(new_index);
            let mc = edge_tris.entry(key(m, c)).or_default();
            mc.push(tj);
            mc.push(new_index);
            if let Some(list) = edge_tris.get_mut(&key(q, c)) {
                for x in list.iter_mut() {
                    if *x == tj {
                        *x = new_index;
                    }
                }
            }
            queue.push((tj, false));
            queue.push((new_index, false));
        }
    }
}

#[cfg(test)]
#[path = "angular_refine_tests.rs"]
mod tests;
