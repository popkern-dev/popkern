//! Side-wall support: corner-sector construction for rim arcs
//! (PK-340) and wall surface authoring.

use popkern_core::tolerance::Tolerance;
use popkern_math::hash::FastHashMap as HashMap;

use crate::error::ShellError;
use popkern_core::constructors::BRepBuilder;
use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::{CurveGeometry, CurveOnEdge};
use popkern_core::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use popkern_core::topology::{
    BRep, EdgeHandle, FaceHandle, HalfEdgeHandle, ShellHandle, VertexHandle,
};
use popkern_math::PortableMath;

use super::VerticalEdge;

/// The sine of the offset direction off the rim under which it runs along
/// the rim to rounding, and tells neither side.
const SIDE_SINE: f64 = 1e-9;

/// Author the wall face's surface.
///
/// With a removed face the wall lies IN that face's original surface
/// (see the block comment below). At a FREE rim (open-sheet thicken,
/// PK-324) there is no removed face; the wall is the ruled strip
/// between the two rim curves, authored as a verified plane — the
/// planar-rim case (sheet bodies with straight rims). A non-planar
/// free rim declines with the edge named: authoring general ruled
/// NURBS walls is recorded Stage-3 work (PK-325), and serving a wrong
/// plane there would be a lie.
pub(super) fn set_wall_surface(
    builder: &mut BRepBuilder,
    outer: &BRep,
    rim_he: HalfEdgeHandle,
    removed_face: Option<FaceHandle>,
    face: FaceHandle,
    [p0, p1, p2, p3]: [Point3; 4],
) -> Result<(), ShellError> {
    // The wall lies IN the removed face's original surface: the outer
    // rim is that face's own boundary, and the inner rim was recomputed
    // as (kept offset × removed ORIGINAL surface) — flush by the rim
    // contract (PK-307). Inheriting the surface covers every rim shape;
    // the former quad-plane fit degenerated on CLOSED rims (v0 == v1
    // collapses the quad) and annulus walls served surface-less —
    // invisible to the structural gate, but tessellation skipped them
    // and every shelled round opening meshed as a hole.
    //
    // Orientation: the wall loop adopts the removed face's own rim
    // half-edge, so its traversal along the rim matches — but the strip
    // lies on the removed face's INTERIOR side of the rim for inward
    // shells (inset rims) and on its EXTERIOR side for outward ones
    // (outset rims), which mirrors the winding. The side is measured:
    // interior-left of the rim traversal under the flag-folded normal
    // vs the actual offset direction (outer rim → skin rim, in-plane).
    if let Some((removed, sof)) =
        removed_face.and_then(|fh| Some((fh, outer.faces.get(fh)?.surface.clone()?)))
    {
        use popkern_core::geometry::surface::SurfaceEval;
        let strip_on_exterior_side = (|| -> Option<bool> {
            let pc = outer.half_edges.get(rim_he)?.pcurve.as_ref()?;
            let (t0, t1) = (pc.t_start, pc.t_end);
            let uv0 = pc.point_at(t0);
            let uv1 = pc.point_at(t0 + (t1 - t0) * 1e-3);
            let q0 = sof.geometry.point_at(uv0.x, uv0.y);
            let q1 = sof.geometry.point_at(uv1.x, uv1.y);
            let rim_dir = (q1 - q0).normalized()?;
            let folded_normal = sof.geometry.normal_at(uv0.x, uv0.y).normalized()?
                * if sof.orientation { 1.0 } else { -1.0 };
            let interior_left = folded_normal.cross(&rim_dir);
            let offset_dir = (p3 - p0).normalized()?;
            let inward = interior_left.dot(&offset_dir);
            (inward.abs() > SIDE_SINE).then_some(inward < 0.0)
        })()
        .ok_or(ShellError::MaterialSenseUnresolved { face: removed })?;
        let mut wall_sof = sof;
        if strip_on_exterior_side {
            wall_sof.orientation = !wall_sof.orientation;
        }
        builder.set_face_surface(face, wall_sof);
        return Ok(());
    }
    if let Some(wall) = circular_rim_wall(builder, outer, rim_he, [p0, p2, p3])? {
        builder.set_face_surface(face, wall);
        return Ok(());
    }
    let Some(surface) = plane_from_quad(p0, p1, p2, p3) else {
        return Err(ShellError::Topology(format!(
            "free-rim wall quad for half-edge {rim_he:?} is degenerate"
        )));
    };
    // Verification: the fourth corner and both rim curve midpoints
    // must lie ON the fitted plane, else the plane is a lie for this
    // rim (curved rims need ruled walls — Stage 3, PK-325).
    let SurfaceGeometry::Plane { origin, normal, .. } = &surface else {
        unreachable!("plane_from_quad returns Plane");
    };
    let plane_dist = |q: &Point3| ((*q - *origin).dot(normal)).abs();
    let lin = Tolerance::default().linear();
    let mut witnesses = vec![p3];
    if let Some(edge) = outer.half_edges.get(rim_he).map(|he| he.edge)
        && let Some(curve) = outer.edges.get(edge).and_then(|e| e.curve.as_ref())
    {
        use popkern_core::geometry::curve::CurveEval;
        witnesses.push(
            curve
                .geometry
                .point_at(curve.t_start + (curve.t_end - curve.t_start) * 0.5),
        );
    }
    if let Some(bad) = witnesses.iter().find(|q| plane_dist(q) > lin) {
        return Err(ShellError::Topology(format!(
            "free-rim wall for half-edge {rim_he:?} is non-planar (witness off-plane by              {:.3e}); ruled free-rim walls are Stage-3 work (PK-325)",
            plane_dist(bad)
        )));
    }
    builder.set_face_surface(
        face,
        SurfaceOnFace {
            geometry: surface,
            orientation: true,
        },
    );

    Ok(())
}

/// The wall of a free rim that is a circle or an arc (a tube's end, a
/// cap's rim): the rim and its offset are coaxial circles, so the wall
/// is exactly a plane (an annulus, the two in one plane), a cylinder
/// (equal radii) or a cone, the strip between them. `None` when the rim
/// is not circular or the offset rim is not coaxial with it (the planar
/// quad path then decides). A closed rim's quad collapsed (its ends are
/// one vertex), so every tube, cap and pipe thickened declined.
///
/// The wall faces out of the body across the rim: away from the sheet
/// face's interior there.
fn circular_rim_wall(
    _builder: &BRepBuilder,
    outer: &BRep,
    rim_he: HalfEdgeHandle,
    [p0, p2, p3]: [Point3; 3],
) -> Result<Option<SurfaceOnFace>, ShellError> {
    use popkern_core::geometry::curve::CurveEval;
    use popkern_core::geometry::surface::SurfaceEval;
    use popkern_core::geometry::uv_projection::project_point_to_uv;
    let lin = Tolerance::default().linear();
    let Some(he) = outer.half_edges.get(rim_he) else {
        return Ok(None);
    };
    let Some(curve) = outer.edges.get(he.edge).and_then(|e| e.curve.as_ref()) else {
        return Ok(None);
    };
    let (c1, axis, r1) = match curve.geometry {
        CurveGeometry::Arc {
            center,
            normal,
            radius,
            ..
        }
        | CurveGeometry::Circle {
            center,
            normal,
            radius,
        } => (center, normal, radius),
        // A rim that traces a circle as a NURBS (a sheet made by
        // removing an extrude's flat faces: the half-pipe's end arcs) is
        // that circle within the linear tolerance; read as no circle, its
        // quad collapsed (an arc's ends and their offsets are collinear)
        // and the thicken declined.
        _ => {
            let range = (
                curve.t_start.min(curve.t_end),
                curve.t_start.max(curve.t_end),
            );
            match popkern_core::geometry::circle_recognition::recognize_circular(
                &curve.geometry,
                range,
                lin,
            ) {
                Some(fit) => (fit.center, fit.normal, fit.radius),
                None => return Ok(None),
            }
        }
    };
    let Some(a) = axis.normalized() else {
        return Ok(None);
    };
    let c2 = c1 + a * (p3 - c1).dot(&a);
    let r2 = (p3 - c2).length();
    // The offset rim's other end must lie on the same circle.
    let c2_end = c1 + a * (p2 - c1).dot(&a);
    if c2_end.distance_to(&c2) > lin || ((p2 - c2).length() - r2).abs() > lin {
        return Ok(None);
    }
    let rise = (c2 - c1).dot(&a);
    let geometry = if rise.abs() <= lin {
        let (u, v) = popkern_core::geometry::analytic_surfaces::orthonormal_basis(a);
        SurfaceGeometry::Plane {
            origin: c1,
            normal: a,
            u_axis: u,
            v_axis: v,
        }
    } else if (r1 - r2).abs() <= lin {
        SurfaceGeometry::Cylinder {
            origin: c1,
            axis: a,
            radius: r1,
        }
    } else {
        // The generator from the rim to its offset meets the axis at
        // the apex, where the radius runs out.
        let slope = (r2 - r1) / rise;
        let apex = c1 - a * (r1 / slope);
        let axis = if slope > 0.0 { a } else { -a };
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle: slope.abs().patan2(1.0),
        }
    };
    // Outward: across the rim, away from the sheet face's interior. The
    // free side of a rim belongs to no loop; the sheet face is across
    // its twin, which runs the other way.
    let on_face = if outer.loops.contains_key(he.loop_) {
        Some(rim_he)
    } else {
        he.mate().filter(|t| {
            outer
                .half_edges
                .get(*t)
                .is_some_and(|h| outer.loops.contains_key(h.loop_))
        })
    };
    let Some(face_he) = on_face else {
        return Ok(None);
    };
    let Some(sheet) = outer
        .half_edges
        .get(face_he)
        .and_then(|h| outer.loops.get(h.loop_))
        .and_then(|l| outer.faces.get(l.face))
        .and_then(|f| f.surface.as_ref())
    else {
        return Ok(None);
    };
    let (t0, t1) = (curve.t_start, curve.t_end);
    let rim_dir = curve.geometry.tangent_at(t0) * if t1 >= t0 { 1.0 } else { -1.0 };
    // The curve runs along its edge's canonical half-edge; the sheet
    // face's half-edge decides the traversal.
    let along_he = if outer
        .edges
        .get(he.edge)
        .is_some_and(|e| e.half_edge == face_he)
    {
        1.0
    } else {
        -1.0
    };
    let Some((u, v)) = project_point_to_uv(&sheet.geometry, &p0) else {
        return Ok(None);
    };
    let folded = sheet.geometry.normal_at(u, v) * if sheet.orientation { 1.0 } else { -1.0 };
    let interior = folded.cross(&(rim_dir * along_he));
    let Some((wu, wv)) = project_point_to_uv(&geometry, &(p0 + (p3 - p0) * 0.5)) else {
        return Ok(None);
    };
    let normal = geometry.normal_at(wu, wv);
    Ok(Some(SurfaceOnFace {
        geometry,
        orientation: normal.dot(&interior) < 0.0,
    }))
}

/// Set a line curve on an edge.
pub(super) fn set_line_curve(
    builder: &mut BRepBuilder,
    edge: EdgeHandle,
    start: Point3,
    end: Point3,
) {
    let direction = end - start;
    builder.set_edge_curve(
        edge,
        CurveOnEdge {
            geometry: CurveGeometry::Line {
                origin: start,
                direction,
            },
            t_start: 0.0,
            t_end: 1.0,
        },
    );
}

/// Compute a planar surface from 4 quad vertices.
///
/// Uses the first 3 vertices to define the plane. Returns `None` if the
/// points are collinear.
pub(super) fn plane_from_quad(
    p0: Point3,
    p1: Point3,
    p2: Point3,
    _p3: Point3,
) -> Option<SurfaceGeometry> {
    let raw_u = p1 - p0;
    let raw_v = p2 - p0;
    let normal = raw_u.cross(&raw_v);
    let normal = normal.normalized()?;
    let u_axis = raw_u.normalized()?;
    let v_proj = raw_v - u_axis * raw_v.dot(&u_axis);
    let v_axis = v_proj.normalized()?;
    Some(SurfaceGeometry::Plane {
        origin: p0,
        normal,
        u_axis,
        v_axis,
    })
}

/// PK-340: close rim-corner arcs left on the inner skin after the
/// quad walls. An arc is a still-loopless builder half-edge whose two
/// endpoints both carry verticals under ONE shared outer vertex; its
/// sector [arc, vertical up, vertical down] is planar in the removed
/// face's surface, adopted from an adjacent wall.
pub(super) fn build_corner_sectors(
    builder: &mut BRepBuilder,
    verticals: &HashMap<(VertexHandle, VertexHandle), VerticalEdge>,
    vertical_faces: &HashMap<(VertexHandle, VertexHandle), FaceHandle>,
    shell_handle: ShellHandle,
) -> Result<Vec<FaceHandle>, ShellError> {
    use popkern_math::hash::FastHashMap as Map;
    let mut by_inner: Map<VertexHandle, Vec<VertexHandle>> = Map::default();
    let mut by_outer: Map<VertexHandle, Vec<VertexHandle>> = Map::default();
    for &(ov, iv) in verticals.keys() {
        by_inner.entry(iv).or_default().push(ov);
        by_outer.entry(ov).or_default().push(iv);
    }
    let mut candidates: Vec<HalfEdgeHandle> = builder
        .brep()
        .half_edges
        .iter()
        .filter(|(_, he)| !builder.brep().loops.contains_key(he.loop_))
        .map(|(h, _)| h)
        .collect();
    candidates.sort();
    let mut faces = Vec::new();
    for he in candidates {
        if builder
            .brep()
            .loops
            .contains_key(builder.brep().half_edges[he].loop_)
        {
            continue; // consumed by an earlier sector this pass
        }
        let x = builder.brep().half_edges[he].origin;
        let Some(twin) = builder.brep().half_edges[he]
            .mate()
            .filter(|t| builder.brep().half_edges.contains_key(*t))
        else {
            continue;
        };
        let y = builder.brep().half_edges[twin].origin;
        // INNER-side arc (classic shell): endpoints are the inner ends
        // of two verticals under one outer vertex. Loop:
        // arc (x → y), up at y (y → ov), down at x (ov → x).
        let inner_side = (|| {
            let (ovs_x, ovs_y) = (by_inner.get(&x)?, by_inner.get(&y)?);
            let ov = *ovs_x.iter().find(|o| ovs_y.contains(o))?;
            let vx = verticals.get(&(ov, x))?;
            let vy = verticals.get(&(ov, y))?;
            Some(([he, vy.up, vx.down], (ov, x), (ov, y)))
        })();
        // OUTER-side arc (midplane outer skin): endpoints are the
        // outer ends of two verticals under one inner vertex. Loop:
        // arc (x → y), down at y (y → iv), up at x (iv → x).
        let outer_side = (|| {
            let (ivs_x, ivs_y) = (by_outer.get(&x)?, by_outer.get(&y)?);
            let iv = *ivs_x.iter().find(|i| ivs_y.contains(i))?;
            let vx = verticals.get(&(x, iv))?;
            let vy = verticals.get(&(y, iv))?;
            Some(([he, vy.down, vx.up], (x, iv), (y, iv)))
        })();
        let Some((loop_hes, key_a, key_b)) = inner_side.or(outer_side) else {
            continue;
        };
        let face = builder.add_face(shell_handle);
        // The arc rounds a corner of the opening: the sector is there for
        // the corner's own arc, which the skin says the source of.
        let arc = builder.brep().half_edges[he].edge;
        builder.brep_mut().made_from(face, [arc.into()]);
        builder
            .add_loop(&loop_hes, face)
            .map_err(ShellError::Core)?;
        let sof = vertical_faces
            .get(&key_a)
            .or_else(|| vertical_faces.get(&key_b))
            .and_then(|wf| builder.brep().faces.get(*wf))
            .and_then(|f| f.surface.clone())
            .ok_or_else(|| {
                ShellError::Topology(
                    "rim-corner sector has no adjacent wall surface to adopt".into(),
                )
            })?;
        builder.set_face_surface(face, sof);
        faces.push(face);
    }
    Ok(faces)
}
