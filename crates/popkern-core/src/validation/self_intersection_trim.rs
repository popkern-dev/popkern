use crate::geometry::Point3;
use crate::geometry::curve::CurveEval;
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};
use self_intersection_trim_touch::same_place;
use self_intersection_trim_trace::{
    TrimOverlapTraceSample, trace_trim_overlap_point, trace_trim_overlap_sample,
};
use self_intersection_uv_containment::{TrimContainment, UvPoint, point_in_uv_loop_periodic};

#[path = "interior_overlap_samples.rs"]
mod interior_overlap_samples;
#[path = "self_intersection_trim_touch.rs"]
mod self_intersection_trim_touch;
#[path = "self_intersection_trim_trace.rs"]
mod self_intersection_trim_trace;
#[path = "self_intersection_uv_containment.rs"]
mod self_intersection_uv_containment;
#[path = "self_intersection_uv_polygon.rs"]
mod self_intersection_uv_polygon;
#[path = "self_intersection_uv_row_runs.rs"]
mod self_intersection_uv_row_runs;
pub use interior_overlap_samples::InteriorOverlapSample;
pub(in crate::validation) use self_intersection_uv_containment::chart_periods;
pub(in crate::validation) use self_intersection_uv_containment::{
    Periods, TrimContainment as TrimContainmentForSense, UvPoint as UvPointForSense,
    point_in_uv_loop_periodic as uv_loop_containment,
};
pub(in crate::validation) use self_intersection_uv_polygon::Refine as OutlineRefine;

impl BRep {
    pub(super) fn intersection_overlaps_face_trims(
        &self,
        face_a: FaceHandle,
        surface_a: &SurfaceGeometry,
        face_b: FaceHandle,
        surface_b: &SurfaceGeometry,
        intersection: &SurfaceSurfaceIntersection,
        linear_tol: f64,
    ) -> bool {
        if let SurfaceSurfaceIntersection::Curve(curve) = intersection {
            if !surface_uses_iterative_projection(surface_a)
                && !surface_uses_iterative_projection(surface_b)
            {
                let points = intersection_sample_points(surface_a, intersection);
                let touch = |i: usize, boundary_on_a: bool| {
                    let ((face, surface), other) = if boundary_on_a {
                        ((face_a, surface_a), (face_b, surface_b))
                    } else {
                        ((face_b, surface_b), (face_a, surface_a))
                    };
                    self.curve_touches_trim_from_outside(
                        face,
                        surface,
                        &curve.curve_3d,
                        i as f64 / (points.len().max(2) - 1) as f64,
                        linear_tol,
                    ) || self
                        .meets_across_boundary_in_touch_band(face, other, &points[i], linear_tol)
                };
                return self.sampled_points_overlap_faces_with(
                    (face_a, surface_a),
                    (face_b, surface_b),
                    &points,
                    linear_tol,
                    Some(&touch),
                );
            }

            let (t0, t1) = curve.curve_3d.parameter_range();
            let (uv1_t0, uv1_t1) = curve.curve_uv1.parameter_range();
            let (uv2_t0, uv2_t1) = curve.curve_uv2.parameter_range();
            if !t0.is_finite()
                || !t1.is_finite()
                || !uv1_t0.is_finite()
                || !uv1_t1.is_finite()
                || !uv2_t0.is_finite()
                || !uv2_t1.is_finite()
                || (t1 - t0).abs() < f64::EPSILON
            {
                return true;
            }

            // Two tiers, as `sampled_points_overlap_faces`: any interior
            // overlap flags; contact Boundary on BOTH trims is served. Whether EXTENDED pure-Boundary contact is a
            // defect is a topological question, not a metric one:
            // faces that share a vertex touch legitimately along
            // tangential bands around it (measured: the uniform-conic
            // N=3 corner's internally tangent strips, once the solver
            // traces grazing contact whole — zero Interior samples at
            // any resolution), while topologically unrelated faces
            // meeting along a line SHOULD share that edge and are
            // flagged with spatial extent (two isolated quads forming
            // an L pin this).
            const SAMPLE_COUNT: usize = 9;
            let faces_share_topology = self.faces_share_any_vertex(face_a, face_b);
            let mut boundary_contacts: Vec<Point3> = Vec::new();
            for i in 0..SAMPLE_COUNT {
                let alpha = i as f64 / (SAMPLE_COUNT - 1) as f64;
                let uv_a = curve.curve_uv1.point_at(uv1_t0 + (uv1_t1 - uv1_t0) * alpha);
                let uv_b = curve.curve_uv2.point_at(uv2_t0 + (uv2_t1 - uv2_t0) * alpha);
                let p = surface_a.point_at(uv_a.x, uv_a.y);
                let uv_b = (uv_b.x, uv_b.y);
                let Some((u, v)) = same_place(surface_b, &p, uv_b, linear_tol) else {
                    continue;
                };
                let uv_b = UvPoint { u, v };
                // Each face is asked about its own image of the sample.
                let read = |face, surface: &SurfaceGeometry, uv: UvPoint| {
                    let class = self.face_trim_classify_uv(face, surface, uv);
                    let place = surface.point_at(uv.u, uv.v);
                    self.on_boundary_in_space(face, &place, class, linear_tol)
                };
                let uv_a = UvPoint {
                    u: uv_a.x,
                    v: uv_a.y,
                };
                let trim_a_contains = read(face_a, surface_a, uv_a);
                let trim_b_contains = read(face_b, surface_b, uv_b);
                trace_trim_overlap_sample(
                    TrimOverlapTraceSample {
                        face: face_a,
                        surface: surface_a,
                        trim_contains: trim_a_contains,
                        uv: uv_a,
                    },
                    TrimOverlapTraceSample {
                        face: face_b,
                        surface: surface_b,
                        trim_contains: trim_b_contains,
                        uv: uv_b,
                    },
                );
                match (trim_a_contains, trim_b_contains) {
                    (Some(TrimContainment::Outside), _) | (_, Some(TrimContainment::Outside)) => {}
                    (Some(TrimContainment::Boundary), Some(TrimContainment::Boundary)) => {
                        if !faces_share_topology
                            && self.point_near_face_boundary(face_a, &p, 2.0 * linear_tol)
                            && self.point_near_face_boundary(face_b, &p, 2.0 * linear_tol)
                        {
                            boundary_contacts.push(p);
                        }
                    }
                    _ => return true,
                }
            }
            return boundary_contacts.iter().enumerate().any(|(i, a)| {
                boundary_contacts
                    .iter()
                    .skip(i + 1)
                    .any(|b| a.distance_to(b) > linear_tol * 10.0)
            });
        }

        let mut points = intersection_sample_points(surface_a, intersection);
        if points.is_empty() {
            return true;
        }
        points = self_intersection_trim_touch::region_samples_within(
            surface_b,
            &points,
            Tolerance::default().linear_reach(),
        );
        if points.is_empty() {
            return false;
        }

        self.sampled_points_overlap_faces(face_a, surface_a, face_b, surface_b, &points, linear_tol)
    }

    /// PK-251: verdict for cylinder × free-form near-crossing samples
    /// — identical two-tier semantics to
    /// [`Self::sampled_points_overlap_faces`], except the free-form
    /// side classifies by its exact sample UV instead of iterative
    /// projection.
    pub(super) fn analytic_free_form_samples_overlap(
        &self,
        cylinder_face: FaceHandle,
        cylinder_surface: &SurfaceGeometry,
        free_form_face: FaceHandle,
        free_form_surface: &SurfaceGeometry,
        samples: &[super::self_intersection::AnalyticFreeFormSample],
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
                UvPoint {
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

    pub(super) fn sampled_points_overlap_faces(
        &self,
        face_a: FaceHandle,
        surface_a: &SurfaceGeometry,
        face_b: FaceHandle,
        surface_b: &SurfaceGeometry,
        points: &[Point3],
        linear_tol: f64,
    ) -> bool {
        self.sampled_points_overlap_faces_with(
            (face_a, surface_a),
            (face_b, surface_b),
            points,
            linear_tol,
            None,
        )
    }

    /// [`Self::sampled_points_overlap_faces`], where a sample on one
    /// face's boundary and inside the other is no overlap when `touch`
    /// (the sample's index, whether the boundary is face A's) says the
    /// curve touches that boundary from outside (PK-1153).
    fn sampled_points_overlap_faces_with(
        &self,
        (face_a, surface_a): (FaceHandle, &SurfaceGeometry),
        (face_b, surface_b): (FaceHandle, &SurfaceGeometry),
        points: &[Point3],
        linear_tol: f64,
        touch: Option<&dyn Fn(usize, bool) -> bool>,
    ) -> bool {
        let surfaces = [surface_a, surface_b];
        let mut boundary_contacts = Vec::new();
        for (i, point) in points.iter().enumerate() {
            let read = |face, surface| {
                let class = self.face_trim_classify_point(face, surface, point, linear_tol);
                self.trim_reading_in_space((face, surface), point, class, linear_tol)
            };
            let trim_a_contains = read(face_a, surface_a);
            let trim_b_contains = read(face_b, surface_b);
            trace_trim_overlap_point(
                face_a,
                surface_a,
                trim_a_contains,
                face_b,
                surface_b,
                trim_b_contains,
                point,
            );
            match (trim_a_contains, trim_b_contains) {
                (Some(TrimContainment::Outside), _) | (_, Some(TrimContainment::Outside)) => {}
                (Some(TrimContainment::Boundary), Some(TrimContainment::Boundary)) => {
                    if !self.faces_share_vertex_at_point(face_a, face_b, point, linear_tol)
                        && self.point_near_face_boundary(face_a, point, 2.0 * linear_tol)
                        && self.point_near_face_boundary(face_b, point, 2.0 * linear_tol)
                    {
                        boundary_contacts.push(*point);
                    }
                }
                (Some(TrimContainment::Boundary), Some(TrimContainment::Interior))
                    if touch.is_some_and(|t| t(i, true)) => {}
                (Some(TrimContainment::Interior), Some(TrimContainment::Boundary))
                    if touch.is_some_and(|t| t(i, false)) => {}
                _ if self_intersection_trim_touch::off_either(point, surfaces, linear_tol) => {}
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

    fn faces_share_vertex_at_point(
        &self,
        face_a: FaceHandle,
        face_b: FaceHandle,
        point: &Point3,
        linear_tol: f64,
    ) -> bool {
        let Some(vertices_a) = self.face_loop_vertices(face_a) else {
            return false;
        };
        let Some(vertices_b) = self.face_loop_vertices(face_b) else {
            return false;
        };
        vertices_a.iter().any(|vertex| {
            vertices_b.contains(vertex)
                && self.vertices[*vertex].position.distance_to(point) <= linear_tol * 10.0
        })
    }

    /// Every vertex on `face`'s loops: the outer loop, each hole's rim
    /// (two faces of a general body can meet only at a vertex of an
    /// inner loop, PK-1118) and each vertex loop's vertex.
    fn face_loop_vertices(&self, face: FaceHandle) -> Option<Vec<crate::topology::VertexHandle>> {
        let face_data = self.faces.get(face)?;
        let mut out = Vec::new();
        for l in std::iter::once(face_data.outer_loop).chain(face_data.inner_loops.iter().copied())
        {
            let loop_data = self.loops.get(l)?;
            let start = loop_data.half_edge;
            if !self.half_edges.contains_key(start) {
                out.extend(loop_data.vertex);
                continue;
            }
            let mut cursor = start;
            let mut closed = false;
            for _ in 0..=self.half_edges.len() {
                let half_edge = self.half_edges.get(cursor)?;
                out.push(half_edge.origin);
                cursor = half_edge.next;
                if cursor == start {
                    closed = true;
                    break;
                }
            }
            if !closed {
                return None;
            }
        }
        out.extend(
            self.face_vertex_loops(face)
                .into_iter()
                .filter_map(|l| self.loops.get(l).and_then(|l| l.vertex)),
        );
        Some(out)
    }

    pub(in crate::validation) fn face_trim_classify_uv(
        &self,
        face_handle: FaceHandle,
        surface: &SurfaceGeometry,
        query: UvPoint,
    ) -> Option<TrimContainment> {
        self.face_trim_classify_uv_band(
            face_handle,
            surface,
            query,
            self.trim_band(surface),
            &|_| false,
        )
    }

    /// The parametric band a trim reading calls `Boundary`.
    pub(in crate::validation) fn trim_band(&self, surface: &SurfaceGeometry) -> f64 {
        // The parametric floor as a tuned length, the band in chart units:
        // a dimensionless floor took over a plane's length band at small
        // scales (fixed-resolution.md S2). Unchanged at the tuned scale.
        let tuned = crate::tuned_scale();
        let base = Tolerance::default().parametric_base() * tuned;
        crate::resolution::in_chart_units(
            base.max(Tolerance::default().linear()).max(1.0e-9 * tuned) * 10.0,
            surface,
        )
    }

    /// [`Self::face_trim_classify_uv`] with an explicit parametric
    /// boundary band `param_tol` (a query within it of a trim is
    /// `Boundary`), the holes `clear` names known not to hold it unread.
    pub(in crate::validation) fn face_trim_classify_uv_band(
        &self,
        face_handle: FaceHandle,
        surface: &SurfaceGeometry,
        query: UvPoint,
        param_tol: f64,
        clear: &dyn Fn(crate::topology::LoopHandle) -> bool,
    ) -> Option<TrimContainment> {
        let face = self.faces.get(face_handle)?;

        let periods = chart_periods(surface);
        let outer = self.loop_uv_polygon(face.outer_loop, surface, query, param_tol)?;
        let mut containment = point_in_uv_loop_periodic(query, &outer, param_tol, periods);
        if containment == TrimContainment::Outside {
            return Some(TrimContainment::Outside);
        }

        for &inner_loop in &face.inner_loops {
            // A sheet's free-boundary mirror is no hole (PK-978).
            if clear(inner_loop) || self.is_mirror_loop(face_handle, inner_loop) {
                continue;
            }
            let inner_polygon = self.loop_uv_polygon(inner_loop, surface, query, param_tol);
            if crate::trace::trace_enabled("self-intersection") {
                eprintln!(
                    "[trim-classify] {face_handle:?} inner {inner_loop:?} polygon={:?} query=({:.4},{:.4})",
                    inner_polygon.as_ref().map(|p| p
                        .iter()
                        .map(|q| format!("({:.3},{:.3})", q.u, q.v))
                        .collect::<Vec<_>>()),
                    query.u,
                    query.v
                );
            }
            if let Some(inner) = inner_polygon {
                match point_in_uv_loop_periodic(query, &inner, param_tol, periods) {
                    TrimContainment::Interior => return Some(TrimContainment::Outside),
                    TrimContainment::Boundary => containment = TrimContainment::Boundary,
                    TrimContainment::Outside => {}
                }
            }
        }

        Some(containment)
    }

    fn face_trim_classify_point(
        &self,
        face_handle: FaceHandle,
        surface: &SurfaceGeometry,
        point: &Point3,
        linear_tol: f64,
    ) -> Option<TrimContainment> {
        // Multi-sheet: on a multi-turn helical face the construction
        // projector's basins land on a neighbouring turn, and the
        // distance guard below then reads a point ON the face Outside
        // (PK-821) — hiding a real crossing there.
        let (u, v) =
            crate::geometry::uv_projection::project_point_to_uv_multisheet(surface, point)?;
        let projected = surface.point_at(u, v);
        if projected.distance_to(point) > linear_tol * 10.0 {
            return Some(TrimContainment::Outside);
        }

        self.face_trim_classify_uv(face_handle, surface, UvPoint { u, v })
    }
}

pub(super) fn intersection_sample_points(
    surface_a: &SurfaceGeometry,
    intersection: &SurfaceSurfaceIntersection,
) -> Vec<Point3> {
    match intersection {
        SurfaceSurfaceIntersection::Curve(curve) => {
            let (t0, t1) = curve.curve_3d.parameter_range();
            if !t0.is_finite() || !t1.is_finite() || (t1 - t0).abs() < f64::EPSILON {
                return Vec::new();
            }

            const SAMPLE_COUNT: usize = 9;
            (0..SAMPLE_COUNT)
                .map(|i| {
                    let alpha = i as f64 / (SAMPLE_COUNT - 1) as f64;
                    curve.curve_3d.point_at(t0 + (t1 - t0) * alpha)
                })
                .collect()
        }
        SurfaceSurfaceIntersection::CoincidentRegion {
            u1_range, v1_range, ..
        } => {
            let mut points = Vec::with_capacity(9);
            for u_alpha in [0.0, 0.5, 1.0] {
                for v_alpha in [0.0, 0.5, 1.0] {
                    let u = u1_range.0 + (u1_range.1 - u1_range.0) * u_alpha;
                    let v = v1_range.0 + (v1_range.1 - v1_range.0) * v_alpha;
                    points.push(surface_a.point_at(u, v));
                }
            }
            points
        }
    }
}

pub(super) fn surface_uses_iterative_projection(surface: &SurfaceGeometry) -> bool {
    matches!(
        surface,
        SurfaceGeometry::Nurbs(_) | SurfaceGeometry::Gregory(_)
    )
}
