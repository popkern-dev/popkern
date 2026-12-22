//! A body's extent and the size box (FD3, `fixed-resolution.md` §3.4).
//!
//! The kernel holds one resolution, 1e-8 m, and the doubles it computes
//! in keep that resolution only within `resolution::SIZE_BOX_HALF` of
//! the origin (`tolerance::LINEAR_ROUNDING` is sized for it).
//!
//! The extent is conservative: a body reported inside is inside. It is
//! the box of the body's vertices and edge curves (lines by their ends,
//! conics by their whole curve, NURBS by their control hull, parabolic
//! and hyperbolic arcs bounded per coordinate over their window), and
//! of what each face holds beyond its boundary. A coordinate is greatest
//! over a face on its boundary or where the surface itself has a
//! greatest value inside the trim, so beyond the edges count: nothing on
//! a plane or a cylinder (every point lies on a ruling between two
//! boundary points), a cone's apex, and a ball's or ring's one extreme
//! point in each direction, each only where the trim test does not say
//! it lies off the face. The whole surface would not do: a part drafted
//! by a hundredth of a degree has its cones' apexes kilometres away. A
//! NURBS surface counts by its control net; a Gregory cap or polyhedral
//! spline by a 9 x 9 sampling (they lie within a blend's width of their
//! edges).

use crate::geometry::curve::CurveGeometry;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::topology::{BRep, FaceHandle};
use crate::validation::FaceUvContainment;
use popkern_math::PortableMath;

impl BRep {
    /// The body's extent: a conservative axis-aligned box (see the
    /// module notes), `None` for an empty body.
    pub fn extent_box(&self) -> Option<Aabb> {
        let mut points: Vec<Point3> = self.vertices.values().map(|v| v.position).collect();
        for edge in self.edges.values() {
            if let Some(curve) = &edge.curve {
                curve_extent(&curve.geometry, &mut points);
            }
        }
        for face in self.faces.keys() {
            self.beyond_boundary(face, &mut points);
        }
        Aabb::from_points(&points)
    }

    /// The extent of one face: a conservative box of its boundary edges
    /// and of what its surface can hold beyond them, `None` for a face
    /// that is not the body's.
    pub fn face_extent_box(&self, face: FaceHandle) -> Option<Aabb> {
        self.faces.get(face)?;
        let mut points = self.face_boundary_points(face);
        self.beyond_boundary(face, &mut points);
        Aabb::from_points(&points)
    }

    /// Points whose box holds `face`'s boundary edges.
    fn face_boundary_points(&self, face: FaceHandle) -> Vec<Point3> {
        let mut points = Vec::new();
        let Some(data) = self.faces.get(face) else {
            return points;
        };
        for l in std::iter::once(data.outer_loop).chain(data.inner_loops.iter().copied()) {
            let Some(start) = self.loops.get(l).map(|l| l.half_edge) else {
                continue;
            };
            let mut cursor = start;
            for _ in 0..=self.half_edges.len() {
                let Some(fin) = self.half_edges.get(cursor) else {
                    break;
                };
                points.extend(self.vertices.get(fin.origin).map(|v| v.position));
                if let Some(curve) = self.edges.get(fin.edge).and_then(|e| e.curve.as_ref()) {
                    curve_extent(&curve.geometry, &mut points);
                }
                cursor = fin.next;
                if cursor == start {
                    break;
                }
            }
        }
        points
    }

    /// Points whose box holds what `face` reaches beyond its boundary
    /// edges (see the module notes).
    fn beyond_boundary(&self, face: FaceHandle, out: &mut Vec<Point3>) {
        let Some(surface) = self.faces.get(face).and_then(|f| f.surface.as_ref()) else {
            return;
        };
        let surface = &surface.geometry;
        // No answer counts as on the face.
        let on_face = |p: &Point3| {
            surface.closest_point(p).is_none_or(|(u, v)| {
                self.face_uv_trim_containment(face, surface, u, v)
                    != Some(FaceUvContainment::Outside)
            })
        };
        match surface {
            SurfaceGeometry::Plane { .. } | SurfaceGeometry::Cylinder { .. } => {}
            SurfaceGeometry::Cone { apex, .. } => {
                // The apex is a point of the chart with no one longitude:
                // read half way to it from the boundary point nearest it,
                // where only a face holding the apex reaches.
                let nearest = self
                    .face_boundary_points(face)
                    .into_iter()
                    .min_by(|a, b| a.distance_to(apex).total_cmp(&b.distance_to(apex)));
                if nearest.is_none_or(|q| on_face(&(*apex + (q - *apex) * 0.5))) {
                    out.push(*apex);
                }
            }
            SurfaceGeometry::Sphere { center, radius, .. } => out.extend(
                directions()
                    .map(|d| *center + d * *radius)
                    .filter(|p| on_face(p)),
            ),
            SurfaceGeometry::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            } => out.extend(
                directions()
                    .map(|d| {
                        // Round the ring the way `d` leans; any way when
                        // it runs along the axis, where the ring is level.
                        let lean = d - *axis * d.dot(axis);
                        let out = lean.normalized().unwrap_or_else(|| {
                            crate::geometry::analytic_surfaces::orthonormal_basis(*axis).0
                        });
                        *center + out * *major_radius + d * *minor_radius
                    })
                    .filter(|p| on_face(p)),
            ),
            SurfaceGeometry::Nurbs(n) => out.extend(n.control_points.iter().copied()),
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => {
                let ((u0, u1), (v0, v1)) = surface.parameter_range();
                for i in 0..=8 {
                    for j in 0..=8 {
                        let u = u0 + (u1 - u0) * f64::from(i) / 8.0;
                        let v = v0 + (v1 - v0) * f64::from(j) / 8.0;
                        out.push(surface.point_at(u, v));
                    }
                }
            }
        }
    }

    /// The extent when it reaches past the size box (any coordinate
    /// beyond `resolution::SIZE_BOX_HALF`), else `None`.
    pub fn outside_size_box(&self) -> Option<Aabb> {
        let extent = self.extent_box()?;
        let half = crate::resolution::SIZE_BOX_HALF;
        let reach = [extent.min, extent.max]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        (reach > half || !reach.is_finite()).then_some(extent)
    }
}

/// Points whose box holds the curve (over its whole extent for conics).
fn curve_extent(curve: &CurveGeometry, out: &mut Vec<Point3>) {
    match curve {
        CurveGeometry::Line { .. } => {}
        CurveGeometry::Circle {
            center,
            normal,
            radius,
        }
        | CurveGeometry::Arc {
            center,
            normal,
            radius,
            ..
        } => {
            // Along an axis at angle θ to the normal a circle reaches r sin θ.
            let n = normal.normalized().unwrap_or(Vec3::Z);
            let across = |c: f64| radius.abs() * (1.0 - c * c).max(0.0).sqrt();
            let reach = Vec3::new(across(n.x), across(n.y), across(n.z));
            out.push(*center - reach);
            out.push(*center + reach);
        }
        CurveGeometry::Ellipse {
            center,
            u_basis,
            v_basis,
            ..
        } => {
            let (a, b) = (*u_basis, *v_basis);
            let reach = Vec3::new(a.x.phypot(b.x), a.y.phypot(b.y), a.z.phypot(b.z));
            out.push(*center - reach);
            out.push(*center + reach);
        }
        CurveGeometry::Parabola {
            vertex,
            linear,
            quadratic,
            t_start,
            t_end,
        } => {
            let t = t_start.abs().max(t_end.abs());
            let reach = magnitudes(*linear) * t + magnitudes(*quadratic) * (t * t);
            out.push(*vertex - reach);
            out.push(*vertex + reach);
        }
        CurveGeometry::Hyperbola {
            center,
            semi_major,
            semi_minor,
            t_start,
            t_end,
        } => {
            let t = t_start.abs().max(t_end.abs());
            let reach = magnitudes(*semi_major) * t.pcosh() + magnitudes(*semi_minor) * t.psinh();
            out.push(*center - reach);
            out.push(*center + reach);
        }
        CurveGeometry::Nurbs(n) => out.extend(n.control_points.iter().copied()),
    }
}

/// The six ways along the axes.
fn directions() -> impl Iterator<Item = Vec3> {
    [
        (1.0, 0.0, 0.0),
        (-1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, -1.0, 0.0),
        (0.0, 0.0, 1.0),
        (0.0, 0.0, -1.0),
    ]
    .into_iter()
    .map(|(x, y, z)| Vec3::new(x, y, z))
}

/// The vector of `v`'s absolute coordinates.
fn magnitudes(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

#[cfg(test)]
#[path = "brep_extent_tests.rs"]
mod tests;
