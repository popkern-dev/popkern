//! Convenience constructors for common solids.
//!
//! Build topology via Euler operators, then attach analytic geometry
//! (line curves and planar surfaces) to all edges and faces.

mod cone;
mod cube;
mod cylinder;
mod frustum;
mod open_box;
mod prism;
mod pyramid;
mod sheet;
mod sheet_helpers;
mod sphere;
mod torus;

/// Direct BRep construction for importers.
pub mod builder;
pub use builder::BRepBuilder;

mod builder_geometry;

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use crate::topology::BRep;

/// A plane through a face's loop corners `points` (in loop order),
/// facing the way the loop winds: the normal is the loop's Newell
/// normal (its area-weighted normal, right whatever corner the loop
/// starts at: three corners read the wrong way at a reflex corner and
/// not at all across collinear ones), the u-axis the first edge of
/// non-zero length, the origin the first corner.
///
/// # Errors
///
/// [`CoreError::DegenerateSurface`] when the loop encloses no area.
pub(crate) fn plane_from_loop(points: &[Point3]) -> Result<SurfaceGeometry, CoreError> {
    let degenerate = || CoreError::DegenerateSurface("loop encloses no area for a plane".into());
    let p0 = *points.first().ok_or_else(degenerate)?;
    let mut newell = crate::geometry::Vec3::new(0.0, 0.0, 0.0);
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        newell = newell
            + crate::geometry::Vec3::new(
                (p.y - q.y) * (p.z + q.z),
                (p.z - q.z) * (p.x + q.x),
                (p.x - q.x) * (p.y + q.y),
            );
    }
    let normal = newell.normalized().ok_or_else(degenerate)?;
    let u_axis = points[1..]
        .iter()
        .find_map(|p| {
            let d = *p - p0;
            let along = d - normal * d.dot(&normal);
            along.normalized()
        })
        .ok_or_else(degenerate)?;
    // v = normal × u, the STEP convention: OpenCASCADE derives v_axis
    // this way from AXIS2_PLACEMENT_3D, so pcurve UV coordinates must
    // use the same frame.
    let v_axis = normal.cross(&u_axis).normalized().ok_or_else(degenerate)?;
    Ok(SurfaceGeometry::Plane {
        origin: p0,
        normal,
        u_axis,
        v_axis,
    })
}

/// Create a line `CurveOnEdge` between two points.
pub(crate) fn line_between(start: Point3, end: Point3) -> CurveOnEdge {
    let direction = end - start;
    CurveOnEdge {
        geometry: CurveGeometry::Line {
            origin: start,
            direction,
        },
        t_start: 0.0,
        t_end: 1.0,
    }
}

impl BRep {
    /// Attach line curves to all edges and planar surfaces to all faces.
    ///
    /// For each edge, computes the line from the origin of one half-edge
    /// to the origin of its twin. For each face, computes a plane from
    /// three vertices of the face's outer loop.
    pub(crate) fn attach_geometry(&mut self) -> Result<(), CoreError> {
        // Attach curves to edges.
        let edge_handles: Vec<_> = self.edges.keys().collect();
        for eh in edge_handles {
            let he_handle = self.edges[eh].half_edge;
            let he = &self.half_edges[he_handle];
            let start_pos = self.vertices[he.origin].position;
            let end = self.fin_end(he_handle).ok_or_else(|| {
                CoreError::InvalidHandle(format!("edge {eh:?} has no end vertex"))
            })?;
            let end_pos = self.vertices[end].position;
            self.set_edge_curve(eh, Some(line_between(start_pos, end_pos)));
        }

        // Attach surfaces to faces.
        let face_handles: Vec<_> = self.faces.keys().collect();
        for fh in face_handles {
            let outer_loop = self.faces[fh].outer_loop;
            let loop_data = self
                .loops
                .get(outer_loop)
                .ok_or_else(|| CoreError::InvalidHandle("face outer loop invalid".into()))?;
            let start_he = loop_data.half_edge;

            // Skip degenerate faces (no half-edges, e.g. the initial mvfs face).
            if !self.half_edges.contains_key(start_he) {
                continue;
            }

            let surface = plane_from_loop(&self.face_outer_loop_positions(fh))?;
            self.set_face_surface(
                fh,
                Some(SurfaceOnFace {
                    geometry: surface,
                    orientation: true,
                }),
            );
        }

        Ok(())
    }

    /// Attach pcurves to all half-edges on faces with planar surfaces.
    ///
    /// For each face with a `Plane` surface, walks the outer loop and computes
    /// a degree-1 NURBS line in UV space for each half-edge. The UV projection
    /// uses the inverse of `point_at(u,v) = origin + u_axis*u + v_axis*v`,
    /// which for orthogonal axes is:
    /// `u = (p - origin) . u_axis / |u_axis|^2`
    /// `v = (p - origin) . v_axis / |v_axis|^2`
    /// Attach or regenerate pcurves for all half-edges on planar faces.
    ///
    /// Used after transforming the BRep to update UV-space pcurves that
    /// depend on the plane's origin and axis vectors.
    pub fn attach_planar_pcurves(&mut self) -> Result<(), CoreError> {
        let face_handles: Vec<_> = self.faces.keys().collect();
        for fh in face_handles {
            let surface_data = match &self.faces[fh].surface {
                Some(sof) => match &sof.geometry {
                    SurfaceGeometry::Plane {
                        origin,
                        u_axis,
                        v_axis,
                        ..
                    } => Some((*origin, *u_axis, *v_axis)),
                    _ => None,
                },
                None => None,
            };

            let (plane_origin, u_axis, v_axis) = match surface_data {
                Some(data) => data,
                None => continue,
            };

            let u_dot_u = u_axis.dot(&u_axis);
            let v_dot_v = v_axis.dot(&v_axis);

            // Skip degenerate axes.
            if u_dot_u < 1e-30 || v_dot_v < 1e-30 {
                continue;
            }

            let outer_loop = self.faces[fh].outer_loop;
            let loop_data = self
                .loops
                .get(outer_loop)
                .ok_or_else(|| CoreError::InvalidHandle("face outer loop invalid".into()))?;
            let start_he = loop_data.half_edge;

            if !self.half_edges.contains_key(start_he) {
                continue;
            }

            // Collect half-edge handles for this loop.
            let mut he_handles = vec![start_he];
            let mut current = self.half_edges[start_he].next;
            while current != start_he {
                he_handles.push(current);
                current = self.half_edges[current].next;
            }

            // Compute and assign pcurves. The plane chart is affine,
            // so straight edges get exact endpoint lines and CURVED
            // edges get their full control polygon projected — a
            // vertex-chord pcurve for a curved edge places the
            // boundary up to the sagitta inside the real face
            // (measured: a boolean's UV clip crossed a cap arc at
            // its CHORD, 7.75 mm off, and the intersection ring
            // never closed).
            let project = |p: &Point3,
                           u_axis: &crate::geometry::Vec3,
                           v_axis: &crate::geometry::Vec3|
             -> Point3 {
                let d = *p - plane_origin;
                Point3::new(d.dot(u_axis) / u_dot_u, d.dot(v_axis) / v_dot_v, 0.0)
            };
            for &heh in &he_handles {
                let origin_pos = self.vertices[self.half_edges[heh].origin].position;
                let next_heh = self.half_edges[heh].next;
                let dest_pos = self.vertices[self.half_edges[next_heh].origin].position;

                let curved_nurbs = self
                    .edges
                    .get(self.half_edges[heh].edge)
                    .and_then(|e| e.curve.as_ref())
                    .and_then(|c| match &c.geometry {
                        crate::geometry::curve::CurveGeometry::Line { .. } => None,
                        crate::geometry::curve::CurveGeometry::Nurbs(n) if n.degree <= 1 => None,
                        // Circles too: a closed rim's chord is one point,
                        // and a transform regenerates planar pcurves here
                        // (every millimetre STEP file is scaled to metres:
                        // its cap rims' pcurves collapsed to their vertex,
                        // 2e-3 off a 1 mm cylinder, FD3 S3).
                        // A circle runs from its edge's own start angle:
                        // a full turn converted whole starts at angle 0,
                        // away from the rim's vertex.
                        crate::geometry::curve::CurveGeometry::Circle {
                            center,
                            normal,
                            radius,
                        } => Some(
                            crate::geometry::curve::CurveGeometry::Arc {
                                center: *center,
                                normal: *normal,
                                radius: *radius,
                                start_angle: c.t_start,
                                end_angle: c.t_end,
                            }
                            .to_nurbs_in_range((c.t_start, c.t_end)),
                        ),
                        other => Some(other.to_nurbs_in_range((c.t_start, c.t_end))),
                    });
                if let Some(n3d) = curved_nurbs {
                    use crate::geometry::curve::CurveEval;
                    // A closed edge (one vertex at both ends) cannot
                    // take its sense from the endpoints, which tie:
                    // its canonical half traverses the curve forward
                    // and the twin backward (the closed-edge
                    // convention, PK-478). Measured: a full-circle
                    // base disc turned with its dome re-derived its
                    // pcurve forward on the twin half, so the loop
                    // wound against its orientation flag.
                    let edge_handle = self.half_edges[heh].edge;
                    let closed = self.half_edges[heh].origin == self.half_edges[next_heh].origin;
                    let forward = if closed {
                        self.edges
                            .get(edge_handle)
                            .is_none_or(|e| e.half_edge == heh)
                    } else {
                        let p_first = n3d.point_at(n3d.parameter_range().0);
                        p_first.distance_to(&origin_pos) <= p_first.distance_to(&dest_pos)
                    };
                    let mut pc = NurbsCurve {
                        degree: n3d.degree,
                        knots: n3d.knots.clone(),
                        control_points: n3d
                            .control_points
                            .iter()
                            .map(|p| project(p, &u_axis, &v_axis))
                            .collect(),
                        weights: n3d.weights.clone(),
                    };
                    if !forward {
                        pc.control_points.reverse();
                        pc.weights.reverse();
                        let (k0, k1) = (
                            pc.knots.first().copied().unwrap_or(0.0),
                            pc.knots.last().copied().unwrap_or(1.0),
                        );
                        pc.knots = pc.knots.iter().rev().map(|&k| k0 + k1 - k).collect();
                    }
                    self.set_fin_pcurve(heh, Some(pc.into()));
                    continue;
                }

                let d_start = origin_pos - plane_origin;
                let u_start = d_start.dot(&u_axis) / u_dot_u;
                let v_start = d_start.dot(&v_axis) / v_dot_v;

                let d_end = dest_pos - plane_origin;
                let u_end = d_end.dot(&u_axis) / u_dot_u;
                let v_end = d_end.dot(&v_axis) / v_dot_v;

                let pcurve = NurbsCurve {
                    degree: 1,
                    knots: vec![0.0, 0.0, 1.0, 1.0],
                    control_points: vec![
                        Point3::new(u_start, v_start, 0.0),
                        Point3::new(u_end, v_end, 0.0),
                    ],
                    weights: vec![1.0, 1.0],
                };

                self.set_fin_pcurve(heh, Some(pcurve.into()));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod canonical_direction_tests;
#[cfg(test)]
mod tests;
