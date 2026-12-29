//! Pair-class fast paths for the self-intersection check: bounded
//! implicit-distance sampling verdicts for cylinder×cylinder and
//! analytic×free-form pairs, where the generic marching solver is
//! disproportionate or pathological (PK-251).

use super::self_intersection_helpers::{
    AnalyticFreeFormSample, analytic_free_form_near_samples, cylinder_cylinder_near_samples,
};
use crate::geometry::surface::SurfaceGeometry;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};
use crate::validation::self_intersection_trim::{
    TrimContainmentForSense as TrimContainment, UvPointForSense,
};

impl BRep {
    /// PK-251 fast path: cylinder × free-form (NURBS/Gregory) pair
    /// verdict via implicit-distance samples of the crossing curve,
    /// classified with the same two-tier trim semantics as
    /// `sampled_points_overlap_faces` — but the free-form side
    /// classifies by its EXACT sample UV rather than iterative
    /// projection. `None` when the pair is not this class.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn bounded_analytic_free_form_trim_overlap(
        &self,
        cylinder_face: FaceHandle,
        cylinder_surface: &SurfaceGeometry,
        free_form_face: FaceHandle,
        free_form_surface: &SurfaceGeometry,
        free_form_u_range: (f64, f64),
        free_form_v_range: (f64, f64),
        linear_tol: f64,
    ) -> Option<bool> {
        let samples = analytic_free_form_near_samples(
            cylinder_surface,
            free_form_surface,
            free_form_u_range,
            free_form_v_range,
            linear_tol,
        )?;
        Some(self.analytic_free_form_samples_overlap(
            cylinder_face,
            cylinder_surface,
            free_form_face,
            free_form_surface,
            &samples,
            linear_tol,
        ))
    }

    /// PK-251: verdict for cylinder × free-form near-crossing samples
    /// — identical two-tier semantics to
    /// [`Self::sampled_points_overlap_faces`], except the free-form
    /// side classifies by its exact sample UV instead of iterative
    /// projection.
    fn analytic_free_form_samples_overlap(
        &self,
        cylinder_face: FaceHandle,
        cylinder_surface: &SurfaceGeometry,
        free_form_face: FaceHandle,
        free_form_surface: &SurfaceGeometry,
        samples: &[AnalyticFreeFormSample],
        linear_tol: f64,
    ) -> bool {
        let mut boundary_contacts = Vec::new();
        for sample in samples {
            let trim_cylinder = self.face_trim_classify_point(
                cylinder_face,
                cylinder_surface,
                &sample.point,
                linear_tol,
            );
            let trim_free_form = self.face_trim_classify_uv(
                free_form_face,
                free_form_surface,
                UvPointForSense {
                    u: sample.free_form_uv.0,
                    v: sample.free_form_uv.1,
                },
            );
            let in_space =
                |at, class| self.trim_reading_in_space(at, &sample.point, class, linear_tol);
            let trim_cylinder = in_space((cylinder_face, cylinder_surface), trim_cylinder);
            let trim_free_form = in_space((free_form_face, free_form_surface), trim_free_form);
            match (trim_cylinder, trim_free_form) {
                (Some(TrimContainment::Outside), _) | (_, Some(TrimContainment::Outside)) => {}
                (Some(TrimContainment::Boundary), Some(TrimContainment::Boundary)) => {
                    if !self.faces_share_vertex_at_point(
                        cylinder_face,
                        free_form_face,
                        &sample.point,
                        linear_tol,
                    ) {
                        boundary_contacts.push(sample.point);
                    }
                }
                (Some(TrimContainment::Boundary), _)
                    if self.meets_boundary_from_outside(
                        (cylinder_face, cylinder_surface),
                        free_form_surface,
                        &sample.point,
                        linear_tol,
                    ) => {}
                (_, Some(TrimContainment::Boundary))
                    if self.meets_boundary_from_outside(
                        (free_form_face, free_form_surface),
                        cylinder_surface,
                        &sample.point,
                        linear_tol,
                    ) => {}
                _ => return true,
            }
        }
        boundary_contacts.iter().enumerate().any(|(i, a)| {
            boundary_contacts
                .iter()
                .skip(i + 1)
                .any(|b| a.distance_to(b) > linear_tol * 10.0)
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn bounded_cylinder_cylinder_trim_overlap(
        &self,
        face_a: FaceHandle,
        surface_a: &SurfaceGeometry,
        u_range_a: (f64, f64),
        v_range_a: (f64, f64),
        face_b: FaceHandle,
        surface_b: &SurfaceGeometry,
        u_range_b: (f64, f64),
        v_range_b: (f64, f64),
        linear_tol: f64,
    ) -> Option<bool> {
        let samples = cylinder_cylinder_near_samples(
            surface_a, u_range_a, v_range_a, surface_b, u_range_b, v_range_b, linear_tol,
        )?;
        // The grid keeps points within 10 tolerances of the other
        // cylinder: near the crossing, not on it. Classified raw, a
        // point inside one strip and in the other's boundary band read
        // as an overlap though it sits up to 10 tolerances off the
        // other surface — a full radius on a corner whose r is 10
        // tolerances, where two strips meet only at the ball's vertex
        // (PK-866). Each sample moves onto both surfaces first; one
        // with no crossing within the tolerance is a near miss.
        let crossings: Vec<_> = samples
            .iter()
            .filter_map(|p| cylinder_pair_crossing_near(surface_a, surface_b, *p, linear_tol))
            .collect();
        if crossings.is_empty()
            || !self.sampled_points_overlap_faces(
                face_a, surface_a, face_b, surface_b, &crossings, linear_tol,
            )
        {
            return Some(false);
        }
        // Meeting points round one definite touch are the touch (asked
        // only of points the trims read as crossing: costly).
        Some(
            !crate::geometry::intersection::touch_ring::points_in_touch_band(
                &crossings,
                (surface_a, (u_range_a, v_range_a)),
                (surface_b, (u_range_b, v_range_b)),
                (linear_tol, Tolerance::default().linear_reach(), {
                    use crate::geometry::intersection::touch_ring::window_extent;
                    window_extent(surface_a, (u_range_a, v_range_a))
                        .max(window_extent(surface_b, (u_range_b, v_range_b)))
                }),
            ),
        )
    }
}

/// The point of both cylinders nearest `start`, by alternating exact
/// projections, or `None` when the sheets do not meet within
/// `linear_tol` there (a near miss; tangent sheets converge slowly but
/// within the iteration cap at tolerance scale).
pub(super) fn cylinder_pair_crossing_near(
    surface_a: &SurfaceGeometry,
    surface_b: &SurfaceGeometry,
    start: crate::geometry::Point3,
    linear_tol: f64,
) -> Option<crate::geometry::Point3> {
    let project = |surface: &SurfaceGeometry, p: crate::geometry::Point3| match surface {
        SurfaceGeometry::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let offset = p - *origin;
            let along = *origin + *axis * offset.dot(axis);
            let radial = p - along;
            let length = radial.length();
            (length > 0.0).then(|| along + radial * (*radius / length))
        }
        _ => None,
    };
    let mut p = start;
    for _ in 0..64 {
        let on_a = project(surface_a, p)?;
        let on_b = project(surface_b, on_a)?;
        let gap = on_a.distance_to(&on_b);
        p = on_b;
        if gap <= 0.1 * linear_tol {
            return Some(p);
        }
    }
    let gap = project(surface_a, p)?.distance_to(&p);
    (gap <= linear_tol).then_some(p)
}
