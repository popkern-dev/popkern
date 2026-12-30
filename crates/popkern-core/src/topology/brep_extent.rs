//! A body's extent and the size box (FD3, `fixed-resolution.md` §3.4).
//!
//! The kernel holds one resolution, 1e-8 m, and the doubles it computes
//! in keep that resolution only within `resolution::SIZE_BOX_HALF` of
//! the origin (`tolerance::LINEAR_ROUNDING` is sized for it).
//!
//! The extent is conservative: a body reported inside is inside. It is
//! the box of the body's vertices and edge curves (lines by their ends,
//! conics exactly over the window their edge uses, NURBS by their
//! control hull), and of what each face holds beyond its boundary. A coordinate is greatest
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

use crate::error::ValidationError;
use crate::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::topology::{BRep, FaceHandle};
use crate::validation::FaceUvContainment;
use popkern_math::PortableMath;

/// What of a face and of a free-form curve an extent counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Reach {
    /// Every extreme point of its surface, trimmed or not.
    Whole,
    /// Those its trims hold; a free-form one by its control net.
    Trimmed,
    /// Those its trims hold; a free-form one by where a coordinate turns.
    Turns,
}

impl BRep {
    /// The body's extent: a conservative axis-aligned box (see the
    /// module notes), `None` for an empty body.
    pub fn extent_box(&self) -> Option<Aabb> {
        self.extent(Reach::Trimmed)
    }

    /// The extent, counting what `reach` says.
    pub(super) fn extent(&self, reach: Reach) -> Option<Aabb> {
        let mut points: Vec<Point3> = self.vertices.values().map(|v| v.position).collect();
        for edge in self.edges.values() {
            if let Some(curve) = &edge.curve {
                curve_extent(curve, reach, &mut points);
            }
        }
        for face in self.faces.keys() {
            self.beyond_boundary(face, reach, &mut points);
        }
        Aabb::from_points(&points)
    }

    /// The extent of one face: a conservative box of its boundary edges
    /// and of what its surface can hold beyond them, `None` for a face
    /// that is not the body's.
    pub fn face_extent_box(&self, face: FaceHandle) -> Option<Aabb> {
        self.faces.get(face)?;
        let mut points = self.face_boundary_points(face);
        self.beyond_boundary(face, Reach::Trimmed, &mut points);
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
                    curve_extent(curve, Reach::Trimmed, &mut points);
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
    fn beyond_boundary(&self, face: FaceHandle, reach: Reach, out: &mut Vec<Point3>) {
        let Some(surface) = self.faces.get(face).and_then(|f| f.surface.as_ref()) else {
            return;
        };
        let surface = &surface.geometry;
        // No answer counts as on the face.
        let on_face = |p: &Point3| {
            reach == Reach::Whole
                || surface.closest_point(p).is_none_or(|(u, v)| {
                    self.face_uv_trim_containment(face, surface, u, v)
                        != Some(FaceUvContainment::Outside)
                })
        };
        if reach == Reach::Turns && surface.is_free_form() {
            return self.face_turns(face, surface, out);
        }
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
    /// beyond `resolution::size_box_half`), else `None`. A body on the
    /// box's face is inside.
    pub fn outside_size_box(&self) -> Option<Aabb> {
        if !crate::mechanism::enabled(crate::mechanism::Mechanism::SizeBox) {
            return None;
        }
        let half = crate::resolution::size_box_half();
        let past = |b: &Aabb| {
            [b.min, b.max]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .any(|c| !c.is_finite() || c.abs() > half)
        };
        // The untrimmed box holds the trimmed one: nearly every body
        // stops here, with no trim test run.
        if !past(&self.extent(Reach::Whole)?) {
            return None;
        }
        self.extent_box().filter(past)
    }

    /// The body, or the rejection when it reaches past the size box.
    ///
    /// # Errors
    ///
    /// [`ValidationError::OutsideSizeBox`] with the body's extent.
    pub fn require_size_box(&self) -> Result<(), ValidationError> {
        match self.outside_size_box() {
            Some(extent) => Err(ValidationError::OutsideSizeBox { extent }),
            None => Ok(()),
        }
    }
}

/// Points whose box holds the part of the curve its edge uses. Never the
/// whole conic: a nearly straight edge is an arc of a circle hundreds of
/// times the body's size.
fn curve_extent(curve: &CurveOnEdge, reach: Reach, out: &mut Vec<Point3>) {
    let window = (
        curve.t_start.min(curve.t_end),
        curve.t_start.max(curve.t_end),
    );
    match &curve.geometry {
        CurveGeometry::Line { .. } => {}
        CurveGeometry::Circle { .. }
        | CurveGeometry::Arc { .. }
        | CurveGeometry::Ellipse { .. } => {
            let b = curve.geometry.curve_bounding_box(window);
            out.extend([b.min, b.max]);
        }
        // A coordinate c + l t + q t² turns at t = -l / 2q.
        CurveGeometry::Parabola {
            linear, quadratic, ..
        } => window_extremes(curve, window, out, |axis| {
            let (l, q) = (axis(*linear), axis(*quadratic));
            (q != 0.0).then(|| -l / (2.0 * q))
        }),
        // A coordinate c + a cosh t + b sinh t turns where tanh t = -b / a.
        CurveGeometry::Hyperbola {
            semi_major,
            semi_minor,
            ..
        } => window_extremes(curve, window, out, |axis| {
            let (a, b) = (axis(*semi_major), axis(*semi_minor));
            (b.abs() < a.abs()).then(|| (-b / a).patanh())
        }),
        CurveGeometry::Nurbs(n) if reach == Reach::Turns => {
            super::brep_bounding_box::curve_turns(curve, n, window, out);
        }
        CurveGeometry::Nurbs(n) => out.extend(n.control_points.iter().copied()),
    }
}

/// The curve's points at the ends of `window` and where a coordinate
/// turns inside it (`turn`, given the coordinate to read).
fn window_extremes(
    curve: &CurveOnEdge,
    window: (f64, f64),
    out: &mut Vec<Point3>,
    turn: impl Fn(fn(Vec3) -> f64) -> Option<f64>,
) {
    let axes: [fn(Vec3) -> f64; 3] = [|v| v.x, |v| v.y, |v| v.z];
    let turns = axes.into_iter().filter_map(turn);
    out.extend(
        [window.0, window.1]
            .into_iter()
            .chain(turns.filter(|t| *t > window.0 && *t < window.1))
            .map(|t| curve.geometry.point_at(t)),
    );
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

#[cfg(test)]
#[path = "brep_extent_tests.rs"]
mod tests;
