//! Booleans between a wire and a solid (plan 4.12 item 1, PK-1068).
//!
//! A wire body is edges on no face (`BodyKind::Wire`). Against a solid
//! it is cut where its curves pierce or leave the solid's faces, and
//! each piece is kept by where it lies:
//!
//! - wire ∩ solid keeps the pieces inside the closed solid, those lying
//!   on its boundary included (the closure of the intersection);
//! - wire − solid keeps the pieces strictly outside;
//! - solid − wire is the solid itself: a wire bounds no volume, so
//!   regularized subtraction removes nothing;
//! - solid ∪ wire is the solid with the wire's outside pieces beside
//!   it, one general body (`BodyKind::General`).
//!
//! The cut parameters are the curve's crossings with every face of the
//! solid's face surfaces (`intersect_surface_curve_dense`, the solver
//! boolean edge-hit discovery uses, so a multi-wrap face misses no
//! crossing), the ends of every stretch the curve lies on one, and its
//! meetings with the solid's edges. A cut outside a face's trim only
//! splits a piece whose halves lie alike; they join again. Each piece between consecutive cuts takes the
//! classification of its midpoint, which the cuts make uniform along
//! the piece: on the boundary when it lies on a face within the
//! tolerance (inside the trim), else `point_in_solid_final`'s verdict. The kept pieces keep the wire's
//! curves (trimmed ranges of the same geometry) and its connectivity: a
//! piece reaching an original vertex reuses one vertex for it, so two
//! wire edges kept up to their shared vertex stay joined. Cuts closer
//! than the linear tolerance in space are one cut.

use popkern_core::answer::{Answer, UndecidedReason};
use popkern_core::constructors::BRepBuilder;
use popkern_core::geometry::curve::{CurveEval, CurveOnEdge};
use popkern_core::geometry::intersection::surface_curve::{
    SurfaceCurveIntersection, intersect_surface_curve_dense,
};
use popkern_core::geometry::intersection::{CurveIntersection, intersect_curves};
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::uv_projection::bounded_parameter_range;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, BodyKind, VertexHandle};

use crate::error::{BoolError, BoolOperation, MergeFault, PointClassification};

/// Where a piece of wire lies against the solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lies {
    Inside,
    On,
    Outside,
}

/// A boolean between a wire body and a solid, in either order (module
/// doc for what each operation keeps).
///
/// # Errors
///
/// [`BoolError::UnsupportedBodyKind`] unless one operand is a wire and
/// the other a solid; [`BoolError::MergeFailed`] when a crossing or a
/// classification declines.
pub fn boolean_with_wire(op: BoolOperation, a: &BRep, b: &BRep) -> Result<BRep, BoolError> {
    popkern_core::kept_report!({
        let tolerance = popkern_core::tolerance::Tolerance::default();
        const ACCEPTED: &[BodyKind] = &[BodyKind::Wire, BodyKind::Solid];
        crate::kind_gate::require_size_box(&[a, b])?;
        let kinds = (a.body_kind(), b.body_kind());
        let unsupported = |operand: usize, kind: BodyKind| BoolError::UnsupportedBodyKind {
            operation: "wire boolean",
            operand,
            kind,
            accepted: ACCEPTED,
        };
        let (wire, solid, wire_first) = match kinds {
            (BodyKind::Wire, BodyKind::Solid) => (a, b, true),
            (BodyKind::Solid, BodyKind::Wire) => (b, a, false),
            (BodyKind::Wire, other) => return Err(unsupported(1, other)),
            (other, _) => return Err(unsupported(0, other)),
        };
        match (op, wire_first) {
            (BoolOperation::Intersection, _) => {
                wire_part(wire, solid, tolerance, |l| l != Lies::Outside)
            }
            (BoolOperation::Subtraction, true) => {
                wire_part(wire, solid, tolerance, |l| l == Lies::Outside)
            }
            (BoolOperation::Subtraction, false) => Ok(solid.clone().as_result()),
            (BoolOperation::Union, _) => {
                let outside = wire_part(wire, solid, tolerance, |l| l == Lies::Outside)?;
                let step = outside.step();
                let mut both = crate::operation::helpers::combine_breps(solid.clone(), outside)?;
                both.follow_history(&step);
                Ok(both)
            }
        }
    })
}

/// The parameters in `(lo, hi)` where `curve` crosses or starts or ends
/// lying on a face of `solid`.
fn cuts(
    curve: &CurveOnEdge,
    (lo, hi): (f64, f64),
    solid: &BRep,
    tolerance: &Tolerance,
) -> Result<Vec<f64>, BoolError> {
    let mut out = Vec::new();
    for (fh, face) in &solid.faces {
        let Some(surface) = face.surface.as_ref() else {
            continue;
        };
        let positions = solid.face_outer_loop_positions(fh);
        let (u_range, v_range) = bounded_parameter_range(&positions, &surface.geometry);
        let hits = intersect_surface_curve_dense(
            &surface.geometry,
            u_range,
            v_range,
            &curve.geometry,
            (lo, hi),
            tolerance,
        )
        .map_err(|e| {
            BoolError::MergeFailed(MergeFault::WireNotMet {
                face: fh,
                why: Box::new(e),
            })
        })?;
        for hit in hits.intersections {
            match hit {
                // Every crossing of the face's surface cuts, trimmed or
                // not: a cut where the surface runs past the face splits
                // a piece whose two halves lie alike, and they join
                // again (a trim test rejected a ball's real crossings at
                // its seam: measured, a circle through it kept whole).
                SurfaceCurveIntersection::Point { t, .. } => out.push(t),
                SurfaceCurveIntersection::Overlap { t_range } => {
                    out.extend([t_range.0, t_range.1]);
                }
            }
        }
    }
    // Where the wire meets an edge of the solid: a stretch on a face
    // starts and ends on the face's boundary, where the face crossing
    // can fall a rounding outside the face's trim (measured: a wire
    // along a rotated cube's top-face edge kept no cut there).
    for (_, edge) in &solid.edges {
        let Some(e) = edge.curve.as_ref() else {
            continue;
        };
        let range = (e.t_start.min(e.t_end), e.t_start.max(e.t_end));
        if range.0 >= range.1 {
            continue;
        }
        let Ok(hits) = intersect_curves(&curve.geometry, (lo, hi), &e.geometry, range, tolerance)
        else {
            continue;
        };
        for hit in hits.intersections {
            match hit {
                CurveIntersection::Point { t1, .. } => out.push(t1),
                CurveIntersection::Overlap { t1_range, .. } => out.extend([t1_range.0, t1_range.1]),
            }
        }
    }
    Ok(out)
}

/// The pieces of `wire` whose lie `keep` accepts, as a wire body.
fn wire_part(
    wire: &BRep,
    solid: &BRep,
    tolerance: Tolerance,
    keep: impl Fn(Lies) -> bool,
) -> Result<BRep, BoolError> {
    let boxes = crate::intersect::compute_face_aabbs(solid);
    let linear = tolerance.linear();
    // On a face: within the tolerance of its surface, inside its trim.
    // Asked first: the ray classifier calls a point on a face outside
    // (measured: a wire along a box's top face).
    // On a surface whose face's trims do not say whether it reaches there
    // is undecided, unless another face holds the point.
    let on_boundary = |p: &popkern_core::geometry::Point3| -> Answer<bool> {
        let mut untold = false;
        for (fh, face) in &solid.faces {
            let Some(surface) = face.surface.as_ref() else {
                continue;
            };
            // The chart the face's trims are in (a plane's own
            // closest-point parameters differ once the body is rotated:
            // measured, a wire on a rotated cube's face read outside).
            let Some((u, v)) =
                popkern_core::geometry::uv_projection::project_point_to_uv(&surface.geometry, p)
            else {
                continue;
            };
            if surface.geometry.point_at(u, v).distance_to(p) > linear {
                continue;
            }
            match crate::classify_uv_loops::point_in_face_region_exact(solid, fh, u, v) {
                Some(true) => return Answer::Known(true),
                Some(false) => {}
                None => untold = true,
            }
        }
        if untold {
            Answer::Undecided(UndecidedReason::TrimUntold)
        } else {
            Answer::Known(false)
        }
    };
    let lies = |t: f64, curve: &CurveOnEdge| -> Result<Lies, BoolError> {
        let p = curve.geometry.point_at(t);
        let undecided = |reason| BoolError::MembershipUndecided { point: p, reason };
        if on_boundary(&p).or_decline(undecided)? {
            return Ok(Lies::On);
        }
        let lies =
            crate::classify::point_in_solid_final(&p, solid, &boxes).or_decline(undecided)?;
        Ok(match lies {
            PointClassification::Inside => Lies::Inside,
            PointClassification::Outside => Lies::Outside,
            PointClassification::OnBoundary => Lies::On,
        })
    };
    let mut builder = BRepBuilder::new();
    // Output vertices standing for the wire's own vertices.
    let mut at_vertex: popkern_math::hash::FastHashMap<VertexHandle, VertexHandle> =
        popkern_math::hash::FastHashMap::default();
    for (eh, edge) in &wire.edges {
        let Some(curve) = edge.curve.as_ref() else {
            return Err(BoolError::MergeFailed(MergeFault::WireEdgeBare {
                edge: eh,
            }));
        };
        let Some((start_vertex, end_vertex)) = wire.edge_vertices(eh) else {
            return Err(BoolError::MergeFailed(MergeFault::WireEdgeBare {
                edge: eh,
            }));
        };
        let (lo, hi) = (
            curve.t_start.min(curve.t_end),
            curve.t_start.max(curve.t_end),
        );
        let mut interior: Vec<f64> = cuts(curve, (lo, hi), solid, &tolerance)?
            .into_iter()
            .filter(|t| *t > lo && *t < hi)
            .collect();
        interior.sort_by(f64::total_cmp);
        // One cut per place in space; the curve's own ends stay apart
        // even where they meet (a closed edge).
        let at = |t: f64| curve.geometry.point_at(t);
        let mut merged: Vec<f64> = vec![lo];
        for t in interior {
            if merged
                .last()
                .is_some_and(|&q| at(q).distance_to(&at(t)) <= linear)
            {
                continue;
            }
            merged.push(t);
        }
        let n = merged.len();
        if n > 1 && at(merged[n - 1]).distance_to(&at(hi)) <= linear {
            merged[n - 1] = hi;
        } else {
            merged.push(hi);
        }
        // Consecutive kept pieces join into one stretch.
        let mut stretches: Vec<(f64, f64)> = Vec::new();
        for w in merged.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if !keep(lies(0.5 * (t0 + t1), curve)?) {
                continue;
            }
            match stretches.last_mut() {
                Some(last) if last.1 == t0 => last.1 = t1,
                _ => stretches.push((t0, t1)),
            }
        }
        let forward = curve.t_start <= curve.t_end;
        // The wire vertex at parameter `t`, if it is an end of the edge.
        let end_at = |t: f64| {
            if t == curve.t_start {
                Some(start_vertex)
            } else if t == curve.t_end {
                Some(end_vertex)
            } else {
                None
            }
        };
        for (t0, t1) in stretches {
            let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
            let mut vertex = |t: f64, builder: &mut BRepBuilder| match end_at(t) {
                Some(v) => *at_vertex.entry(v).or_insert_with(|| {
                    let made = builder.add_vertex(wire.vertices[v].position);
                    builder.brep_mut().taken_from(made, wire, v);
                    made
                }),
                None => builder.add_vertex(curve.geometry.point_at(t)),
            };
            let v_from = vertex(from, &mut builder);
            // A whole closed edge keeps its one vertex.
            let closed = end_at(from).is_some() && end_at(from) == end_at(to);
            let v_to = if closed {
                v_from
            } else {
                vertex(to, &mut builder)
            };
            let (made, _, _) = builder.add_edge(v_from, v_to);
            builder.brep_mut().taken_from(made, wire, eh);
            builder.set_edge_curve(
                made,
                CurveOnEdge {
                    geometry: curve.geometry.clone(),
                    t_start: from,
                    t_end: to,
                },
            );
        }
    }
    Ok(builder.build_unchecked())
}

#[cfg(test)]
#[path = "wire_boolean_tests.rs"]
mod tests;
