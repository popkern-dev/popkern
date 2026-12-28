//! Operand edges lying in the other operand's face (edge-in-face
//! interference, PK-971 / plan §4.3a).
//!
//! When an edge of one operand lies, within tolerance, inside a face of
//! the other, the face must be imprinted along it: the edge bounds the
//! two regions of that face. The face-face solver does not reliably
//! deliver that curve, because it runs exactly along the boundary of
//! the edge's own face, where trim clipping keeps or drops it on
//! rounding. Measured: a hinge leaf's strip edge lying in the other
//! leaf's coplanar-opposite bottom face had no record, so the bottom
//! face's fragment spanned the 0.04-wide sliver and the cell complex
//! declined an ambiguous radial order on the knuckle rim (PK-1017).
//!
//! This pass recovers the curve from the interference itself, as
//! OCCT's edge/face interference records an edge "in" a face: for
//! every edge of X that lies on a planar face f of Y and inside f's
//! region along its whole length, each face g of X at the edge (other
//! than one coincident with f, whose overlap the coincidence engine
//! owns) gets a record (g, f) along the edge — unless the solver
//! already delivered one covering it. The record's uv curves are exact
//! where the geometry allows (affine projection onto planes) and
//! verified against the 3D curve otherwise; an unverifiable image adds
//! nothing, leaving today's behaviour.
//!
//! Scope: planar receiving faces, the measured cases (the region test
//! is exact on non-periodic charts only), and edges lying on the plane
//! along their whole length; each span of such an edge inside the
//! face's region is imprinted. Curved receiving faces, and edges that
//! leave the plane part-way, are follow-ups.

use popkern_core::answer::Answer;
use popkern_core::geometry::close_call::nearer_parallel_than;
use popkern_core::geometry::curve::{CurveEval, CurveGeometry, closest_point_in_window};
use popkern_core::geometry::curve_account::{CurveAccount, CurveMethod};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle, HalfEdgeHandle};

use crate::coincidence::CoincidenceMap;
use crate::intersect::IntersectionRecord;
use crate::intersect_edge_in_face_spans::{PlaneChart, inside_spans};

/// Samples along an edge for the on-face and coverage tests.
const EDGE_SAMPLES: usize = 16;

/// Append the records of every operand edge lying in the other
/// operand's planar face that the solver did not deliver.
pub(crate) fn recover_edge_in_face_records(
    a: &BRep,
    b: &BRep,
    aabbs_a: &[(FaceHandle, Aabb)],
    aabbs_b: &[(FaceHandle, Aabb)],
    coincidence: &CoincidenceMap,
    records: &mut Vec<IntersectionRecord>,
    tolerance: &Tolerance,
) {
    let mut found = Vec::new();
    let mut superseded: Vec<usize> = Vec::new();
    for (x_is_a, x, y, aabbs_y) in [(true, a, b, aabbs_b), (false, b, a, aabbs_a)] {
        // The receiving faces' hull, padded as the per-face test pads
        // the sample box: an edge whose conservative box stays clear of
        // it meets none of them (PK-1032: rejected before sampling).
        let corners: Vec<Point3> = aabbs_y.iter().flat_map(|(_, f)| [f.min, f.max]).collect();
        let region = sample_box(&corners, 2.0 * tolerance.linear());
        for (eh, edge) in &x.edges {
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            let mut hull = vec![
                curve.geometry.point_at(curve.t_start),
                curve.geometry.point_at(curve.t_end),
            ];
            match &curve.geometry {
                // The whole control polygon holds the span, unclipped.
                CurveGeometry::Nurbs(n) if n.weights.iter().all(|w| *w > 0.0) => {
                    hull.extend_from_slice(&n.control_points)
                }
                CurveGeometry::Line { .. }
                | CurveGeometry::Circle { .. }
                | CurveGeometry::Arc { .. }
                | CurveGeometry::Ellipse { .. }
                | CurveGeometry::Parabola { .. }
                | CurveGeometry::Hyperbola { .. }
                | CurveGeometry::Nurbs(_) => {
                    crate::intersect::conservative_curve_extent(curve, &mut hull)
                }
            }
            if !sample_box(&hull, 0.0).overlaps(&region, 0.0) {
                continue;
            }
            if !curve_meets_vertices(x, edge.half_edge, curve, tolerance) {
                continue;
            }
            let samples: Vec<Point3> = (0..=EDGE_SAMPLES)
                .map(|k| {
                    let s = k as f64 / EDGE_SAMPLES as f64;
                    curve
                        .geometry
                        .point_at(curve.t_start + s * (curve.t_end - curve.t_start))
                })
                .collect();
            let ebox = sample_box(&samples, tolerance.linear());
            for (fh, fbox) in aabbs_y {
                if !ebox.overlaps(fbox, tolerance.linear()) {
                    continue;
                }
                let Some(chart) = plane_chart(y, *fh) else {
                    continue;
                };
                // The whole edge on the plane; its spans in the region.
                if !samples.iter().all(|p| {
                    (*p - chart.chart.origin).dot(&chart.normal).abs() <= tolerance.linear()
                }) {
                    continue;
                }
                let window = (
                    curve.t_start.min(curve.t_end),
                    curve.t_start.max(curve.t_end),
                );
                let spans = inside_spans(&curve.geometry, window, y, *fh, &chart.chart, tolerance);
                let faces = edge_faces(x, eh);
                let pair = |g: FaceHandle| if x_is_a { (g, *fh) } else { (*fh, g) };
                let one_place = |g: FaceHandle| {
                    let (face_a, face_b) = pair(g);
                    coincidence.holds(face_a, face_b)
                };
                // An edge between two faces that are both one place with `fh`
                // still divides it: each of them shares its own part of
                // `fh`. No other pair delivers that, so the first does.
                let between = match faces.as_slice() {
                    [(first, _), (second, _)] if one_place(*first) && one_place(*second) => {
                        Some(*first)
                    }
                    _ => None,
                };
                for (span, &(g, he)) in spans
                    .iter()
                    .flat_map(|s| faces.iter().map(move |gh| (*s, gh)))
                {
                    let (face_a, face_b) = pair(g);
                    let span_samples: Vec<Point3> = (0..=EDGE_SAMPLES)
                        .map(|k| {
                            let s = k as f64 / EDGE_SAMPLES as f64;
                            curve.geometry.point_at(span.0 + s * (span.1 - span.0))
                        })
                        .collect();
                    // A record of either face along the edge already
                    // imprints `fh` there: the clip gives a cut riding
                    // the edge to one of its faces (half-open), so a
                    // second copy would have both claim it.
                    let delivered = faces.iter().any(|&(g2, _)| {
                        let (fa, fb) = pair(g2);
                        covered(records, fa, fb, &span_samples, tolerance)
                            || covered(&found, fa, fb, &span_samples, tolerance)
                    });
                    if delivered || (one_place(g) && between != Some(g)) {
                        continue;
                    }
                    let Some(record) =
                        edge_record(x, g, he, y, *fh, curve, span, x_is_a, tolerance)
                    else {
                        if popkern_core::trace::trace_enabled("boolean") {
                            eprintln!(
                                "  [edge-in-face] {eh:?} in {fh:?}: uv image unverified, skipped"
                            );
                        }
                        continue;
                    };
                    if popkern_core::trace::trace_enabled("boolean") {
                        eprintln!(
                            "  [edge-in-face] {} edge {eh:?} lies in {fh:?}: record ({face_a:?},{face_b:?})",
                            if x_is_a { "A" } else { "B" }
                        );
                    }
                    // A solver record of the pair running part of the way
                    // along the edge (the march along a sheet's boundary
                    // row stopped halfway, PK-1200) gives way to the
                    // whole edge's.
                    superseded.extend(along_edge(records, face_a, face_b, curve, span, tolerance));
                    found.push(record);
                }
            }
        }
    }
    superseded.sort_unstable();
    superseded.dedup();
    for i in superseded.into_iter().rev() {
        records.remove(i);
    }
    records.extend(found);
}

/// The records of pair `(face_a, face_b)` lying wholly along `curve`'s
/// `span`, by index.
fn along_edge(
    records: &[IntersectionRecord],
    face_a: FaceHandle,
    face_b: FaceHandle,
    curve: &popkern_core::geometry::CurveOnEdge,
    span: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<usize> {
    let reach = tolerance.linear() * 10.0;
    records
        .iter()
        .enumerate()
        .filter(|(_, r)| r.face_a == face_a && r.face_b == face_b)
        .filter(|(_, r)| {
            let c = &r.curve.curve_3d;
            let (t0, t1) = c.parameter_range();
            (0..=EDGE_SAMPLES).all(|k| {
                let p = c.point_at(t0 + (t1 - t0) * k as f64 / EDGE_SAMPLES as f64);
                let t = closest_point_in_window(&curve.geometry, &p, span.0, span.1);
                curve.geometry.point_at(t).distance_to(&p) <= reach
            })
        })
        .map(|(i, _)| i)
        .collect()
}

/// Whether the edge's curve ends at its vertices (either way round).
/// A body whose vertices were moved without its curves has edges that
/// lie nowhere near its faces' boundaries; reading those curves would
/// imprint where the body is not.
fn curve_meets_vertices(
    brep: &BRep,
    he: HalfEdgeHandle,
    curve: &popkern_core::geometry::CurveOnEdge,
    tolerance: &Tolerance,
) -> bool {
    let vertex = |h: HalfEdgeHandle| {
        brep.half_edges
            .get(h)
            .and_then(|d| brep.vertices.get(d.origin))
            .map(|v| v.position)
    };
    // A sheet's free edge is a lone fin: its far end is where the next
    // half-edge of its loop starts.
    let Some(far) = brep
        .half_edges
        .get(he)
        .and_then(|h| h.mate().or(Some(h.next)))
    else {
        return false;
    };
    let (Some(p), Some(q)) = (vertex(he), vertex(far)) else {
        return false;
    };
    let (s, e) = (
        curve.geometry.point_at(curve.t_start),
        curve.geometry.point_at(curve.t_end),
    );
    let reach = tolerance.linear() * 10.0;
    (s.distance_to(&p) <= reach && e.distance_to(&q) <= reach)
        || (s.distance_to(&q) <= reach && e.distance_to(&p) <= reach)
}

/// Box of `pts`, padded by `pad`.
fn sample_box(pts: &[Point3], pad: f64) -> Aabb {
    let mut lo = Point3::new(f64::MAX, f64::MAX, f64::MAX);
    let mut hi = Point3::new(f64::MIN, f64::MIN, f64::MIN);
    for p in pts {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    let d = Vec3::new(pad, pad, pad);
    Aabb {
        min: lo - d,
        max: hi + d,
    }
}

/// Face `fh`'s plane chart and normal, when its surface is a plane.
struct PlanarFace {
    chart: PlaneChart,
    normal: Vec3,
}

/// Face `fh`'s plane, if it is planar.
fn plane_chart(brep: &BRep, fh: FaceHandle) -> Option<PlanarFace> {
    let surf = brep.faces.get(fh)?.surface.as_ref()?;
    let SurfaceGeometry::Plane {
        origin,
        normal,
        u_axis,
        v_axis,
    } = &surf.geometry
    else {
        return None;
    };
    Some(PlanarFace {
        chart: PlaneChart {
            origin: *origin,
            u_axis: *u_axis,
            v_axis: *v_axis,
        },
        normal: *normal,
    })
}

/// The faces at an edge, each with its half-edge there (a seam's face
/// once).
fn edge_faces(brep: &BRep, eh: EdgeHandle) -> Vec<(FaceHandle, HalfEdgeHandle)> {
    let mut out: Vec<(FaceHandle, HalfEdgeHandle)> = Vec::new();
    let Some(he0) = brep.edges.get(eh).map(|e| e.half_edge) else {
        return out;
    };
    let twin = brep.half_edges.get(he0).and_then(|h| h.mate());
    for he in std::iter::once(he0).chain(twin) {
        let Some(face) = brep
            .half_edges
            .get(he)
            .and_then(|h| brep.loops.get(h.loop_))
            .map(|l| l.face)
        else {
            continue;
        };
        if !out.iter().any(|(f, _)| *f == face) {
            out.push((face, he));
        }
    }
    out
}

/// Whether a record of the pair already runs along every sample. Read
/// on the record's curve, not a polyline of it: a chord of a circle's
/// 64-gon sags far past tolerance (1.6e-3 at radius 1.3).
pub(crate) fn covered(
    records: &[IntersectionRecord],
    face_a: FaceHandle,
    face_b: FaceHandle,
    samples: &[Point3],
    tolerance: &Tolerance,
) -> bool {
    let reach = tolerance.linear() * 10.0;
    let pair: Vec<&IntersectionRecord> = records
        .iter()
        .filter(|r| r.face_a == face_a && r.face_b == face_b)
        .collect();
    !pair.is_empty()
        && samples.iter().all(|p| {
            pair.iter().any(|r| {
                let c = &r.curve.curve_3d;
                let (t0, t1) = c.parameter_range();
                c.point_at(closest_point_in_window(c, p, t0, t1))
                    .distance_to(p)
                    <= reach
            })
        })
}

/// The record (g, f) along the edge, oriented as the edge's curve.
#[allow(clippy::too_many_arguments)]
pub(crate) fn edge_record(
    x: &BRep,
    g: FaceHandle,
    he: HalfEdgeHandle,
    y: &BRep,
    f: FaceHandle,
    curve: &popkern_core::geometry::CurveOnEdge,
    (t0, t1): (f64, f64),
    x_is_a: bool,
    tolerance: &Tolerance,
) -> Option<IntersectionRecord> {
    let window = (
        curve.t_start.min(curve.t_end),
        curve.t_start.max(curve.t_end),
    );
    let curve_3d = curve.geometry.to_nurbs_in_range((t0, t1));
    let surf_g = &x.faces.get(g)?.surface.as_ref()?.geometry;
    let surf_f = &y.faces.get(f)?.surface.as_ref()?.geometry;
    let uv_f = match plane_image(surf_f, &curve_3d) {
        Some(uv) => uv,
        None => chart_image(y, f, surf_f, &curve_3d, tolerance)?,
    };
    let uv_g = match plane_image(surf_g, &curve_3d) {
        Some(uv) => uv,
        // The edge's own image names the side of a seam and holds at a pole;
        // resampled it may stray between its samples (a dome's rim), and is
        // fitted then.
        None => pcurve_image(x, he, surf_g, &curve.geometry, window, (t0, t1), tolerance)
            .or_else(|| chart_image(x, g, surf_g, &curve_3d, tolerance))?,
    };
    let mid = curve_3d.point_at(0.5 * (t0 + t1));
    let (ug, vg) = surf_g.closest_point(&mid)?;
    let (uf, vf) = surf_f.closest_point(&mid)?;
    let (ng, nf) = (surf_g.normal_at(ug, vg), surf_f.normal_at(uf, vf));
    let is_tangent = nearer_parallel_than(&ng, &nf, tolerance.angular()) == Answer::Known(true);
    let (s1, s2) = if x_is_a {
        (surf_g, surf_f)
    } else {
        (surf_f, surf_g)
    };
    let (face_a, face_b, curve_uv1, curve_uv2) = if x_is_a {
        (g, f, uv_g, uv_f)
    } else {
        (f, g, uv_f, uv_g)
    };
    Some(IntersectionRecord {
        face_a,
        face_b,
        curve: CurveOnSurface {
            curve_3d,
            curve_uv1,
            curve_uv2,
            is_closed: false,
            account: CurveAccount::shared(CurveMethod::EdgeInFace, s1, s2),
        },
        is_tangent,
        is_coincident: false,
    })
}

#[cfg(test)]
#[path = "intersect_edge_in_face_tests.rs"]
mod tests;

#[path = "intersect_edge_in_face_images.rs"]
mod images;
use images::{chart_image, pcurve_image, plane_image};
