//! `SurfaceEval` implementations for analytic surface types.

use popkern_math::PortableMath;
use std::f64::consts::TAU;

use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::sphere_eval::{SphereTrig, sphere_first_partials};
use crate::geometry::surface::{
    SurfaceEval, SurfaceGeometry, bounding_box_by_sampling, closest_point_gauss_newton_bounded,
};
use crate::geometry::{Point3, Vec3};

/// Given a unit vector `axis`, return two unit vectors `(perp1, perp2)` such that
/// `(perp1, perp2, axis)` forms a right-handed orthonormal frame.
///
/// `perp1` is the Gram–Schmidt projection of a reference cardinal direction onto the
/// plane perpendicular to `axis`, so the frame is stable and deterministic.
/// Build an orthonormal basis perpendicular to `axis`.
///
/// Returns `(perp1, perp2)` where both are unit vectors perpendicular
/// to `axis` and to each other. The STEP exporter uses `perp1` as the
/// `ref_direction` for `AXIS2_PLACEMENT_3D` to ensure UV frame alignment.
pub fn orthonormal_basis(axis: Vec3) -> (Vec3, Vec3) {
    // Choose a reference cardinal that is least parallel to axis.
    let reference = if axis.x.abs() <= axis.y.abs() && axis.x.abs() <= axis.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if axis.y.abs() <= axis.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };

    // Gram–Schmidt: project `reference` onto the plane perpendicular to `axis`.
    let proj = reference - axis * reference.dot(&axis);
    let perp1 = proj.normalized().unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    // perp2 completes the right-handed frame: perp2 = perp1 × axis... but we want
    // (perp1, perp2, axis) right-handed, so perp2 = axis × perp1 gives left-hand order.
    // Use perp2 = perp1.cross(axis) to keep right-handed (perp1 × perp2 = axis).
    // Actually for right-handed: perp1 × perp2 = axis, so perp2 = axis × perp1 negated,
    // i.e. perp2 = perp1 × axis... Let's just do perp2 = axis.cross(perp1) and negate
    // if needed. Simplest: perp2 = perp1 rotated 90° around axis = axis × perp1 (but this
    // gives perp2 such that perp2 × axis = perp1, i.e. right-handed is axis,perp1,perp2).
    // For our surfaces we just need two perpendicular vectors; use cross product directly.
    let perp2 = axis.cross(&perp1);
    (perp1, perp2)
}

/// A sphere chart's local vector (`x`, `y` along the first and second
/// vectors of `orthonormal_basis(axis)`, `z` along the pole `axis`)
/// in world coordinates. The world-+Z chart maps by identity, so
/// spheres stored before the axis existed evaluate bit-identically.
pub fn sphere_to_world(axis: &Vec3, local: Vec3) -> Vec3 {
    if *axis == Vec3::Z {
        return local;
    }
    let (e1, e2) = orthonormal_basis(*axis);
    e1 * local.x + e2 * local.y + *axis * local.z
}

/// A world vector in a sphere chart's local frame (the inverse of
/// [`sphere_to_world`]): the frame is orthonormal, so its components
/// are dot products.
pub fn sphere_to_local(axis: &Vec3, world: Vec3) -> Vec3 {
    if *axis == Vec3::Z {
        return world;
    }
    let (e1, e2) = orthonormal_basis(*axis);
    Vec3::new(world.dot(&e1), world.dot(&e2), world.dot(axis))
}

impl SurfaceEval for SurfaceGeometry {
    fn point_at(&self, u: f64, v: f64) -> Point3 {
        match self {
            SurfaceGeometry::Plane {
                origin,
                u_axis,
                v_axis,
                ..
            } => *origin + *u_axis * u + *v_axis * v,
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let radial = perp1 * (radius * u.pcos()) + perp2 * (radius * u.psin());
                *origin + radial + *axis * v
            }
            SurfaceGeometry::Cone {
                apex,
                axis,
                half_angle,
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let r = v * half_angle.ptan();
                let radial = perp1 * (r * u.pcos()) + perp2 * (r * u.psin());
                *apex + *axis * v + radial
            }
            SurfaceGeometry::Sphere {
                center,
                radius,
                axis,
            } => {
                // Standard spherical in the chart frame: u = longitude
                // [0, 2π), v = colatitude [0, π], the pole `axis` at v = 0.
                let local = SphereTrig::at(u, v).point(*radius);
                *center + sphere_to_world(axis, local)
            }
            SurfaceGeometry::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let tube_center_offset =
                    perp1 * (major_radius * u.pcos()) + perp2 * (major_radius * u.psin());
                let tube_radial = (perp1 * u.pcos() + perp2 * u.psin()) * (minor_radius * v.pcos());
                let tube_axial = *axis * (minor_radius * v.psin());
                *center + tube_center_offset + tube_radial + tube_axial
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.point_at(u, v),
            SurfaceGeometry::Gregory(g) => g.point_at(u, v),
            SurfaceGeometry::PolyhedralSpline(p) => p.point_at(u, v),
        }
    }

    fn partial_u(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { u_axis, .. } => *u_axis,
            SurfaceGeometry::Cylinder { axis, radius, .. } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                perp1 * (-radius * u.psin()) + perp2 * (radius * u.pcos())
            }
            SurfaceGeometry::Cone {
                axis, half_angle, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let r = v * half_angle.ptan();
                perp1 * (-r * u.psin()) + perp2 * (r * u.pcos())
            }
            SurfaceGeometry::Sphere { radius, axis, .. } => {
                // d/du: (-sin(u)*sin(v), cos(u)*sin(v), 0)
                sphere_to_world(axis, SphereTrig::at(u, v).partial_u(*radius))
            }
            SurfaceGeometry::Torus {
                axis,
                major_radius,
                minor_radius,
                ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                // d/du of tube_center_offset + tube_radial
                let d_center =
                    perp1 * (-major_radius * u.psin()) + perp2 * (major_radius * u.pcos());
                let d_radial = (perp1 * (-u.psin()) + perp2 * u.pcos()) * (minor_radius * v.pcos());
                d_center + d_radial
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.partial_u(u, v),
            SurfaceGeometry::Gregory(g) => g.partial_u(u, v),
            SurfaceGeometry::PolyhedralSpline(p) => p.partial_u(u, v),
        }
    }

    fn partial_v(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { v_axis, .. } => *v_axis,
            SurfaceGeometry::Cylinder { axis, .. } => *axis,
            SurfaceGeometry::Cone {
                axis, half_angle, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let tan_ha = half_angle.ptan();
                perp1 * (tan_ha * u.pcos()) + perp2 * (tan_ha * u.psin()) + *axis
            }
            SurfaceGeometry::Sphere { radius, axis, .. } => {
                // d/dv: (cos(u)*cos(v), sin(u)*cos(v), -sin(v))
                sphere_to_world(axis, SphereTrig::at(u, v).partial_v(*radius))
            }
            SurfaceGeometry::Torus {
                axis, minor_radius, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                // d/dv of tube_radial + tube_axial
                let d_radial = (perp1 * u.pcos() + perp2 * u.psin()) * (-minor_radius * v.psin());
                let d_axial = *axis * (minor_radius * v.pcos());
                d_radial + d_axial
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.partial_v(u, v),
            SurfaceGeometry::Gregory(g) => g.partial_v(u, v),
            SurfaceGeometry::PolyhedralSpline(p) => p.partial_v(u, v),
        }
    }

    fn first_partials(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        match self {
            SurfaceGeometry::Nurbs(nurbs) => nurbs.first_partials(u, v),
            SurfaceGeometry::Sphere { radius, axis, .. } => {
                sphere_first_partials(*radius, axis, u, v)
            }
            SurfaceGeometry::Gregory(g) => g.first_partials(u, v),
            _ => (self.partial_u(u, v), self.partial_v(u, v)),
        }
    }

    fn point_and_first_partials(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        match self {
            SurfaceGeometry::Gregory(g) => g.point_and_first_partials(u, v),
            _ => {
                let (du, dv) = self.first_partials(u, v);
                (self.point_at(u, v), du, dv)
            }
        }
    }

    fn normal_at(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { normal, .. } => *normal,
            SurfaceGeometry::Sphere { radius, axis, .. } => {
                let (du, dv) = sphere_first_partials(*radius, axis, u, v);
                du.cross(&dv)
            }
            _ => {
                let (du, dv) = self.first_partials(u, v);
                du.cross(&dv)
            }
        }
    }

    fn parameter_periodicity(&self) -> (Option<f64>, Option<f64>) {
        match self {
            SurfaceGeometry::Plane { .. } => (None, None),
            SurfaceGeometry::Cylinder { .. } => (Some(TAU), None),
            SurfaceGeometry::Cone { .. } => (Some(TAU), None),
            SurfaceGeometry::Sphere { .. } => (Some(TAU), None),
            SurfaceGeometry::Torus { .. } => (Some(TAU), Some(TAU)),
            SurfaceGeometry::Nurbs(n) => (n.u_period(), n.v_period()),
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => (None, None),
        }
    }

    fn evaluation_wrap(&self) -> crate::geometry::EvaluationWrap {
        match self {
            SurfaceGeometry::Nurbs(n) => n.evaluation_wrap(),
            _ => crate::geometry::EvaluationWrap::default(),
        }
    }

    fn parameter_range(&self) -> ((f64, f64), (f64, f64)) {
        match self {
            SurfaceGeometry::Plane { .. } => (
                (f64::NEG_INFINITY, f64::INFINITY),
                (f64::NEG_INFINITY, f64::INFINITY),
            ),
            SurfaceGeometry::Cylinder { .. } => ((0.0, TAU), (f64::NEG_INFINITY, f64::INFINITY)),
            SurfaceGeometry::Cone { .. } => ((0.0, TAU), (0.0, f64::INFINITY)),
            SurfaceGeometry::Sphere { .. } => ((0.0, TAU), (0.0, std::f64::consts::PI)),
            SurfaceGeometry::Torus { .. } => ((0.0, TAU), (0.0, TAU)),
            SurfaceGeometry::Nurbs(nurbs) => nurbs.parameter_range(),
            // Gregory: both variants evaluate on the unit square
            // `[0, 1] × [0, 1]`. The triangular form restricts to
            // the simplex `u + v ≤ 1`; callers that need to clip
            // outside-domain samples should check the domain
            // directly. The bounding box in parameter space is
            // the full unit square for uniformity with tensor-
            // product surfaces.
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => {
                ((0.0, 1.0), (0.0, 1.0))
            }
        }
    }

    fn second_partial_uu(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { .. } => Vec3::zero(),
            SurfaceGeometry::Cylinder { axis, radius, .. } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                perp1 * (-radius * u.pcos()) + perp2 * (-radius * u.psin())
            }
            SurfaceGeometry::Cone {
                axis, half_angle, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let r = v * half_angle.ptan();
                perp1 * (-r * u.pcos()) + perp2 * (-r * u.psin())
            }
            SurfaceGeometry::Sphere { radius, axis, .. } => sphere_to_world(
                axis,
                Vec3::new(
                    -radius * v.psin() * u.pcos(),
                    -radius * v.psin() * u.psin(),
                    0.0,
                ),
            ),
            SurfaceGeometry::Torus {
                axis,
                major_radius,
                minor_radius,
                ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let d2_center =
                    perp1 * (-major_radius * u.pcos()) + perp2 * (-major_radius * u.psin());
                let d2_radial =
                    (perp1 * (-u.pcos()) + perp2 * (-u.psin())) * (minor_radius * v.pcos());
                d2_center + d2_radial
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.second_partial_uu(u, v),
            // Gregory: finite-difference on the closed-form
            // first partial. The rational inner-CP blend has a
            // closed-form 2nd derivative (a ratio with `D^3` in
            // the denominator) but we defer the analytic form to
            // a later commit; FD here is already 1e-7-accurate
            // on unit-scale patches and matches the trait's
            // default implementation exactly.
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => {
                let h = 1e-7;
                let fwd = self.partial_u(u + h, v);
                let bwd = self.partial_u(u - h, v);
                (fwd - bwd) * (1.0 / (2.0 * h))
            }
        }
    }

    fn second_partial_uv(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { .. } => Vec3::zero(),
            SurfaceGeometry::Cylinder { .. } => Vec3::zero(),
            SurfaceGeometry::Cone {
                axis, half_angle, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let tan_ha = half_angle.ptan();
                perp1 * (-tan_ha * u.psin()) + perp2 * (tan_ha * u.pcos())
            }
            SurfaceGeometry::Sphere { radius, axis, .. } => sphere_to_world(
                axis,
                Vec3::new(
                    -radius * u.psin() * v.pcos(),
                    radius * u.pcos() * v.pcos(),
                    0.0,
                ),
            ),
            SurfaceGeometry::Torus {
                axis, minor_radius, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                (perp1 * (-u.psin()) + perp2 * u.pcos()) * (-minor_radius * v.psin())
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.second_partial_uv(u, v),
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => {
                let h = 1e-7;
                let fwd = self.partial_u(u, v + h);
                let bwd = self.partial_u(u, v - h);
                (fwd - bwd) * (1.0 / (2.0 * h))
            }
        }
    }

    fn second_partial_vv(&self, u: f64, v: f64) -> Vec3 {
        match self {
            SurfaceGeometry::Plane { .. } => Vec3::zero(),
            SurfaceGeometry::Cylinder { .. } => Vec3::zero(),
            SurfaceGeometry::Cone { .. } => Vec3::zero(),
            SurfaceGeometry::Sphere { radius, axis, .. } => sphere_to_world(
                axis,
                Vec3::new(
                    -radius * u.pcos() * v.psin(),
                    -radius * u.psin() * v.psin(),
                    -radius * v.pcos(),
                ),
            ),
            SurfaceGeometry::Torus {
                axis, minor_radius, ..
            } => {
                let (perp1, perp2) = orthonormal_basis(*axis);
                let d2_radial = (perp1 * u.pcos() + perp2 * u.psin()) * (-minor_radius * v.pcos());
                let d2_axial = *axis * (-minor_radius * v.psin());
                d2_radial + d2_axial
            }
            SurfaceGeometry::Nurbs(nurbs) => nurbs.second_partial_vv(u, v),
            SurfaceGeometry::Gregory(_) | SurfaceGeometry::PolyhedralSpline(_) => {
                let h = 1e-7;
                let fwd = self.partial_v(u, v + h);
                let bwd = self.partial_v(u, v - h);
                (fwd - bwd) * (1.0 / (2.0 * h))
            }
        }
    }

    fn closest_point(&self, point: &Point3) -> Option<(f64, f64)> {
        // NURBS delegates to its knot-span-aware seeded projection —
        // the generic 5×5 multi-start cannot resolve a multi-sheet
        // chart (PK-446: a 6.5-turn coil wall answered a rim
        // projection 6e-2 of surface away). Analytic surfaces honor
        // the domain: non-periodic axes must not return extrapolated
        // parameters the surface never takes (the periodic axes keep
        // their wrap-around freedom).
        if let SurfaceGeometry::Nurbs(nurbs) = self {
            return nurbs.closest_point(point);
        }
        // Analytic surfaces invert their own parameterisation exactly
        // (PK-737: the multi-start missed a near-axis cylinder foot by
        // 0.18); the patch types keep the bounded multi-start.
        super::analytic_closest::analytic_closest_point(self, point)
            .or_else(|| closest_point_gauss_newton_bounded(self, point, self.is_periodic()))
    }

    fn bounding_box(&self, u_range: (f64, f64), v_range: (f64, f64)) -> Aabb {
        bounding_box_by_sampling(self, u_range, v_range)
    }
}

#[cfg(test)]
#[path = "analytic_surfaces_tests.rs"]
mod tests;

/// O(1) signed distance from a point to an analytic surface's
/// implicit form: positive on the side the surface normal's
/// parameterization treats as "outside the primitive" (outside the
/// cylinder/sphere/torus tube, the normal side of a plane, outside
/// the cone). `None` for free-form surfaces, which have no implicit
/// form.
pub fn analytic_signed_distance(surface: &SurfaceGeometry, p: &Point3) -> Option<f64> {
    match surface {
        SurfaceGeometry::Plane { origin, normal, .. } => Some((*p - *origin).dot(normal)),
        SurfaceGeometry::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let d = *p - *origin;
            let along = d.dot(axis);
            let radial = d - *axis * along;
            Some(radial.length() - radius)
        }
        SurfaceGeometry::Sphere { center, radius, .. } => Some(p.distance_to(center) - radius),
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let d = *p - *apex;
            let along = d.dot(axis);
            let radial = (d - *axis * along).length();
            Some(radial * half_angle.pcos() - along * half_angle.psin())
        }
        SurfaceGeometry::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => {
            let d = *p - *center;
            let along = d.dot(axis);
            let radial = (d - *axis * along).length();
            let in_plane = (radial - major_radius).phypot(along);
            Some(in_plane - minor_radius)
        }
        _ => None,
    }
}

/// How far a point is from an analytic surface, a cone taken on both sides
/// of its tip as its chart runs. `None` for free-form surfaces.
pub(crate) fn analytic_gap(surface: &SurfaceGeometry, p: &Point3) -> Option<f64> {
    match surface {
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let d = *p - *apex;
            let along = d.dot(axis);
            let radial = (d - *axis * along).length();
            Some((radial * half_angle.pcos() - along.abs() * half_angle.psin()).abs())
        }
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => {
            analytic_signed_distance(surface, p).map(f64::abs)
        }
    }
}
