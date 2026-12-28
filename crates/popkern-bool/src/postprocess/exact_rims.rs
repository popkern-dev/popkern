//! Exact rims (PK-417): intersection edges that trace a circle leave
//! the boolean as the analytic `Arc` they are.
//!
//! The pipeline carries every intersection curve as a NURBS triple —
//! including the rational circles the plane × cylinder / cone solvers
//! author exactly — so a bore's rims reached the result as NURBS:
//! `circular()` could not select them, fillets and STEP consumers lost
//! the analytic path, and two rims of one bore differed in spelling
//! from the extruded cylinder's own caps. This pass runs at the tail
//! of output post-processing: every NURBS edge whose samples lie on
//! one circle within the body's tolerance is re-spelled as an
//! angle-parameterised `Arc` with pcurves co-parameterised on both
//! faces (the exact plane arm where it applies, the chart fit
//! elsewhere), verified sample for sample before the edge is
//! rewritten. An edge that fails any check keeps its NURBS.
//!
//! Scope: rims and seam pieces on analytic faces (plane, cylinder,
//! cone, sphere, torus) of every boolean result — bores, countersinks
//! and cut slots (subtraction), boss junctions (union), sphere and
//! torus caps. Sphere and torus rims and seams joined the scope with
//! PK-418 once the mesher put every hole ring of a periodic chart on
//! the outer ring's period sheet and the sphere/torus iso-circle
//! pcurve arms made those rims exact by construction; union and
//! intersection rims joined with PK-419 once the fillet's spine
//! walker seeded a closed rim at its own station (a midpoint seed had
//! converged to the antipodal ball, which an exact arc exposed and a
//! NURBS rim only escaped by ULP luck).

use popkern_core::geometry::Point3;
use popkern_core::geometry::circle_recognition::{
    CircleFit, arc_between, arc_on_edge, recognize_circular,
};
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::curve::{CurveEval as _, CurveOnEdge};
use popkern_core::geometry::pcurve::Pcurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::edge_pcurve_reauthor::coparameterised_pcurves;
use popkern_core::topology::{BRep, EdgeHandle};
use popkern_math::roots::{circles_meet, half_chord};

/// What the pass did.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ExactRimReport {
    /// NURBS edges re-spelled as arcs.
    pub promoted: usize,
    /// Circular edges left as NURBS because a pcurve could not be
    /// authored or verified on one of their faces.
    pub declined: usize,
}

/// Promote every circular NURBS edge of `brep` to an exact `Arc`.
pub fn promote_exact_rims(brep: &mut BRep, tolerance: &Tolerance) -> ExactRimReport {
    let gate = tolerance.linear();
    let mut report = ExactRimReport::default();
    let edges: Vec<EdgeHandle> = brep.edges.keys().collect();
    for edge in edges {
        // Only NURBS edges are candidates, and a two-point degree-1
        // span is a straight segment the recognizer's sagitta test
        // rejects anyway — skipped before sampling (and before cloning
        // every edge's curve: PK-804).
        let Some(CurveGeometry::Nurbs(n)) = brep
            .edges
            .get(edge)
            .and_then(|e| e.curve.as_ref())
            .map(|c| &c.geometry)
        else {
            continue;
        };
        if n.degree == 1
            && n.control_points.len() == 2
            && n.control_points[0] != n.control_points[1]
        {
            continue;
        }
        let Some(curve) = brep.edges.get(edge).and_then(|e| e.curve.clone()) else {
            continue;
        };
        if !rim_between_analytic_faces(brep, edge) {
            continue;
        }
        let range = (curve.t_start, curve.t_end);
        let Some(fit) = recognize_circular(&curve.geometry, range, gate) else {
            continue;
        };
        // Where the two faces meet in an exact circle (sphere × sphere,
        // plane × sphere), the arc is that circle when the fit is it: the
        // fit inherits its samples' error (a ball-ball arc whose clipped
        // end was exact came out 1.6e-7 off both spheres).
        // Only where the edge's own ends lie on that circle (well inside
        // the tolerance): a vertex glued a tolerance off it (two rims a
        // tolerance apart) keeps the fit, which passes through it, or the
        // arc would open its loop by that much.
        let ends_on = |center: Point3, normal: popkern_core::geometry::Vec3, radius: f64| {
            [curve.t_start, curve.t_end].iter().all(|&t| {
                let p = curve.geometry.point_at(t);
                let off = p - center;
                let height = off.dot(&normal);
                let radial = (off - normal * height).length();
                height.abs().max((radial - radius).abs()) <= 1e-3 * gate
            })
        };
        let fit = match surfaces_circle(brep, edge) {
            Some((center, normal, radius))
                if center.distance_to(&fit.center) <= 10.0 * gate
                    && (radius - fit.radius).abs() <= 10.0 * gate
                    && normal.cross(&fit.normal).length() <= 1e-6
                    && ends_on(center, normal, radius) =>
            {
                CircleFit {
                    center,
                    normal: if normal.dot(&fit.normal) >= 0.0 {
                        normal
                    } else {
                        -normal
                    },
                    radius,
                    ..fit
                }
            }
            _ => fit,
        };
        // The arc runs the old curve's way, from the vertex at its
        // start to the vertex at its end: each half-edge keeps the
        // sense it had along its curve.
        let arc = match vertex_ends(brep, edge, &curve, gate) {
            Some((start, end)) => arc_between(&fit, fit.normal, start, end),
            None => arc_on_edge(&curve.geometry, range, &fit),
        };
        // The arc ends where the circle passes its vertices; a vertex the
        // circle passes farther than the vertex's tolerance (and than the
        // old curve's end lay) keeps the fit, which ends on it (measured:
        // a frustum record's piece split at a cylinder seam's hit 7.8e-7
        // off the record, the circle 1.5e-6 off the vertex, the loop open).
        if !arc_ends_within_vertices(brep, edge, &curve, &arc) {
            report.declined += 1;
            continue;
        }
        match coparameterised_pcurves(brep, edge, &arc, gate * 10.0, tolerance) {
            Some(pcurves) => {
                if popkern_core::trace::trace_enabled("exact-rims") {
                    for (he, pcurve) in &pcurves {
                        let before = brep.half_edges.get(*he).and_then(|h| h.pcurve.as_ref());
                        let show = |p: &Pcurve| {
                            let a = p.point_at(p.t_start);
                            let b = p.point_at(p.t_end);
                            let m = p.point_at(p.t_start + (p.t_end - p.t_start) * 0.25);
                            format!(
                                "t=[{:.3},{:.3}] uv ({:.3},{:.3})->({:.3},{:.3}) q=({:.3},{:.3})",
                                p.t_start, p.t_end, a.x, a.y, b.x, b.y, m.x, m.y
                            )
                        };
                        eprintln!(
                            "[exact-rims] edge {edge:?} he {he:?}: before {} | after {}",
                            before.map(show).unwrap_or_else(|| "none".into()),
                            show(pcurve)
                        );
                    }
                }
                brep.set_edge_curve(edge, Some(arc));
                for (he, pcurve) in pcurves {
                    brep.set_fin_pcurve(he, Some(pcurve));
                }
                report.promoted += 1;
            }
            None => report.declined += 1,
        }
    }
    report
}

/// Whether each end of `arc` lies on the edge's vertex nearest it within
/// the vertex's tolerance, or no farther than `curve`'s own end did.
fn arc_ends_within_vertices(
    brep: &BRep,
    edge: EdgeHandle,
    curve: &CurveOnEdge,
    arc: &CurveOnEdge,
) -> bool {
    let Some((va, vb)) = brep.edge_vertices(edge) else {
        return true;
    };
    let vertices = [va, vb];
    let ends = |c: &CurveOnEdge| [c.geometry.point_at(c.t_start), c.geometry.point_at(c.t_end)];
    let (old, new) = (ends(curve), ends(arc));
    (0..2).all(|k| {
        let Some((v, d_old)) = vertices
            .iter()
            .filter_map(|&v| Some((v, brep.vertices.get(v)?.position.distance_to(&old[k]))))
            .min_by(|a, b| a.1.total_cmp(&b.1))
        else {
            return true;
        };
        let d_new = brep.vertices[v].position.distance_to(&new[k]);
        d_new <= brep.vertex_tolerance(v).max(d_old)
    })
}

/// The edge's vertex positions at the curve's start and end, when
/// each curve end lies within `gate` of one of the edge's two
/// vertices: the arc is anchored at them (PK-944). The forward
/// half-edge does not always run its curve forward (a graph-merge
/// rim's does not), so the pairing is by distance, not by sense. The vertices are what the neighbouring edges share; a
/// sampled curve's end can sit 2e-9 along the circle from its vertex
/// (a sphere's rim split at its seam), and an arc started there gave
/// the rim's iso-circle pcurve a u the seam meridian's pcurve did not
/// reach, so the face's parameter-space boundary missed closing by
/// that much and its area was 3.4e-10 off. A vertex farther than the
/// gate is not this edge's end in any sense the arc can honour, and
/// the curve's own ends stand.
fn vertex_ends(
    brep: &BRep,
    edge: EdgeHandle,
    curve: &CurveOnEdge,
    gate: f64,
) -> Option<(Point3, Point3)> {
    let forward = brep.half_edges.get(brep.edges.get(edge)?.half_edge)?;
    let backward = forward.mate().and_then(|m| brep.half_edges.get(m))?;
    let a = brep.vertices.get(forward.origin)?.position;
    let b = brep.vertices.get(backward.origin)?.position;
    let (first, last) = (
        curve.geometry.point_at(curve.t_start),
        curve.geometry.point_at(curve.t_end),
    );
    let near = |v: Point3, p: Point3| v.distance_to(&p) <= gate;
    if near(a, first) && near(b, last) {
        Some((a, b))
    } else if near(b, first) && near(a, last) {
        Some((b, a))
    } else {
        None
    }
}

/// The promotion's scope: an edge whose faces are analytic surfaces of
/// the bore, boss, countersink and cap class — planes, cylinders,
/// cones, spheres and tori — including a periodic seam (both
/// half-edges on one face): a boolean splits a sphere's or torus's
/// seam meridian into pieces it re-spells as NURBS, and those pieces
/// are the same exact circle as the primitive's own seam. Free-form
/// (NURBS, Gregory, polyhedral-spline) faces keep their NURBS rims:
/// their pcurves are fits either way and the arc spelling buys the
/// consumer nothing it can select on.
fn rim_between_analytic_faces(brep: &BRep, edge: EdgeHandle) -> bool {
    let Some(e) = brep.edges.get(edge) else {
        return false;
    };
    let Some(forward) = brep.half_edges.get(e.half_edge) else {
        return false;
    };
    let Some(backward) = forward.mate().and_then(|m| brep.half_edges.get(m)) else {
        return false;
    };
    let face_of = |loop_| brep.loops.get(loop_).map(|l| l.face);
    let (Some(fa), Some(fb)) = (face_of(forward.loop_), face_of(backward.loop_)) else {
        return false;
    };
    [fa, fb].iter().all(|f| {
        let surface = brep.faces.get(*f).and_then(|f| f.surface.as_ref());
        surface.is_some_and(|s| !s.geometry.is_free_form())
    })
}

/// The exact circle in which the edge's two faces meet, when they are two
/// spheres or a plane and a sphere (the pairs whose intersection is a
/// circle in closed form).
fn surfaces_circle(
    brep: &BRep,
    edge: EdgeHandle,
) -> Option<(Point3, popkern_core::geometry::Vec3, f64)> {
    let e = brep.edges.get(edge)?;
    let forward = brep.half_edges.get(e.half_edge)?;
    let backward = brep.half_edges.get(forward.mate()?)?;
    let surface_of = |l| {
        let face = brep.loops.get(l)?.face;
        brep.faces.get(face)?.surface.as_ref().map(|s| &s.geometry)
    };
    let (a, b) = (surface_of(forward.loop_)?, surface_of(backward.loop_)?);
    let sphere_plane = |c: Point3, r: f64, o: Point3, n: popkern_core::geometry::Vec3| {
        let dist = (c - o).dot(&n);
        let rim = half_chord(r, dist).filter(|rim| *rim > 0.0)?;
        Some((c - n * dist, n, rim))
    };
    match (a, b) {
        (
            SurfaceGeometry::Sphere {
                center: c1,
                radius: r1,
                ..
            },
            SurfaceGeometry::Sphere {
                center: c2,
                radius: r2,
                ..
            },
        ) => {
            let axis = *c2 - *c1;
            let d = axis.length();
            if d <= 0.0 {
                return None;
            }
            let n = axis * (1.0 / d);
            let met = circles_meet(d, *r1, *r2).filter(|met| met.half > 0.0)?;
            Some((*c1 + n * met.along, n, met.half))
        }
        (
            SurfaceGeometry::Sphere { center, radius, .. },
            SurfaceGeometry::Plane { origin, normal, .. },
        )
        | (
            SurfaceGeometry::Plane { origin, normal, .. },
            SurfaceGeometry::Sphere { center, radius, .. },
        ) => sphere_plane(*center, *radius, *origin, *normal),
        (SurfaceGeometry::Plane { .. }, SurfaceGeometry::Plane { .. })
        | (
            SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_)
            | SurfaceGeometry::Nurbs(_),
            _,
        )
        | (
            _,
            SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_)
            | SurfaceGeometry::Nurbs(_),
        ) => None,
    }
}
