//! An edge whose face holds it on an exact iso-line takes that line as
//! its curve (FD3 S3, docs/architecture/fixed-resolution.md).
//!
//! A blend strip running onto a cylinder ends on one of the cylinder's
//! circles; the strip's torus ends on one of its own. Both faces hold
//! the same circle exactly, yet a producer that fitted the edge from
//! samples stores a cubic through them, 4e-4 off both at unit scale,
//! which the kernel's 1e-8 resolution reads as an inconsistency. Where
//! one face's fin lies on an exact iso-line of its surface (a line or a
//! circle of a plane, cylinder, cone or torus, or a NURBS iso-curve) and
//! every other face of the edge holds that same curve within half the
//! tolerance, the iso-curve becomes the edge's curve, run from its start
//! vertex. An edge it does not bring within the tolerance keeps its
//! curve.

use crate::geometry::analytic_curves::circle_basis;
use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::uv_projection::project_point_to_uv_multisheet;
use crate::geometry::{CurveEval, CurveGeometry, CurveOnEdge, Point3, PortableMath, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, EdgeHandle, HalfEdgeHandle};

/// Rounding of an exact iso-line's held coordinate (relative), and of a
/// closed edge's zero sweep.
const ISO_FLAT: f64 = 1e-12;

/// Samples along an edge where a face's hold on a curve is measured.
const HOLD_SAMPLES: usize = 32;

/// An iso-line of a surface: `u` held (`along_v`) or `v` held.
#[derive(Clone, Copy)]
struct Iso {
    along_v: bool,
    value: f64,
}

impl BRep {
    /// Give each of `edges` whose curve strays from its faces by more
    /// than half the linear tolerance the exact iso-curve one face holds
    /// it on, where every face holds that curve. Returns the edges whose
    /// curve was replaced.
    pub fn adopt_exact_iso_curves(&mut self, edges: &[EdgeHandle]) -> Vec<EdgeHandle> {
        let half = 0.5 * Tolerance::default().linear();
        let mut adopted = Vec::new();
        for &edge in edges {
            if self.measure_edge_deviation(edge) <= half {
                continue;
            }
            let fins = self.edge_fins(edge);
            let Some(curve) = fins
                .iter()
                .find_map(|&fin| self.iso_curve_of_fin(edge, fin))
            else {
                continue;
            };
            if !fins
                .iter()
                .all(|&fin| self.fin_face_holds(fin, &curve, half))
            {
                continue;
            }
            let before = self.edges.get(edge).and_then(|e| e.curve.clone());
            self.set_edge_curve(edge, Some(curve));
            if self.measure_edge_deviation(edge) <= half {
                adopted.push(edge);
            } else {
                self.set_edge_curve(edge, before);
            }
        }
        adopted
    }

    /// The exact iso-curve fin `fin` of `edge` lies on, run from the
    /// edge's start vertex to its end, or `None`.
    fn iso_curve_of_fin(&self, edge: EdgeHandle, fin: HalfEdgeHandle) -> Option<CurveOnEdge> {
        let he = self.half_edges.get(fin)?;
        let surface = &self
            .faces
            .get(self.loops.get(he.loop_)?.face)?
            .surface
            .as_ref()?
            .geometry;
        let pc = he.pcurve.as_ref()?;
        let (a, b) = pc.parameter_range();
        let uv: Vec<_> = (0..=8)
            .map(|k| pc.point_at(a + (b - a) * k as f64 / 8.0))
            .collect();
        let flat = |vals: Vec<f64>| {
            let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
            let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (max - min <= ISO_FLAT * max.abs().max(1.0)).then_some(0.5 * (min + max))
        };
        let iso = if let Some(u) = flat(uv.iter().map(|p| p.x).collect()) {
            Iso {
                along_v: true,
                value: u,
            }
        } else {
            let v = flat(uv.iter().map(|p| p.y).collect())?;
            Iso {
                along_v: false,
                value: v,
            }
        };
        let e = self.edges.get(edge)?;
        let start = self
            .vertices
            .get(self.half_edges.get(e.half_edge)?.origin)?
            .position;
        let end = self
            .vertices
            .get(
                self.half_edges
                    .get(self.half_edges.get(e.half_edge)?.next)?
                    .origin,
            )?
            .position;
        // A point inside the edge, to tell a circle's arc from its rest.
        let mid_uv = pc.point_at(0.5 * (a + b));
        let mid = surface.point_at(mid_uv.x, mid_uv.y);
        iso_curve(surface, iso, start, mid, end, Tolerance::default().linear())
    }

    /// Whether the face of `fin` holds `curve` within `band`.
    fn fin_face_holds(&self, fin: HalfEdgeHandle, curve: &CurveOnEdge, band: f64) -> bool {
        let Some(surface) = self
            .half_edges
            .get(fin)
            .and_then(|he| self.loops.get(he.loop_))
            .and_then(|l| self.faces.get(l.face))
            .and_then(|f| f.surface.as_ref())
        else {
            return false;
        };
        (0..=HOLD_SAMPLES).all(|k| {
            let t = curve.t_start + (curve.t_end - curve.t_start) * k as f64 / HOLD_SAMPLES as f64;
            let p = curve.geometry.point_at(t);
            project_point_to_uv_multisheet(&surface.geometry, &p)
                .is_some_and(|(u, v)| surface.geometry.point_at(u, v).distance_to(&p) <= band)
        })
    }
}

/// The iso-curve `iso` of `surface` from `start` through `mid` to `end`.
fn iso_curve(
    surface: &SurfaceGeometry,
    iso: Iso,
    start: Point3,
    mid: Point3,
    end: Point3,
    linear: f64,
) -> Option<CurveOnEdge> {
    let circle = |center: Point3, normal: Vec3, radius: f64| {
        circle_through(center, normal, radius, start, mid, end)
    };
    match (surface, iso.along_v) {
        (SurfaceGeometry::Plane { .. }, _)
        | (SurfaceGeometry::Cylinder { .. }, true)
        | (SurfaceGeometry::Cone { .. }, true) => CurveOnEdge::line_segment(start, end, linear),
        (
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            },
            false,
        ) => circle(*origin + *axis * iso.value, *axis, *radius),
        (
            SurfaceGeometry::Cone {
                apex,
                axis,
                half_angle,
            },
            false,
        ) => circle(
            *apex + *axis * iso.value,
            *axis,
            iso.value * half_angle.ptan(),
        ),
        (
            SurfaceGeometry::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            },
            along_v,
        ) => {
            let (p1, p2) = orthonormal_basis(*axis);
            if along_v {
                // u held: a meridian circle round the tube.
                let radial = p1 * iso.value.pcos() + p2 * iso.value.psin();
                circle(
                    *center + radial * *major_radius,
                    radial.cross(axis),
                    *minor_radius,
                )
            } else {
                // v held: a parallel circle round the axis.
                let r = *major_radius + *minor_radius * iso.value.pcos();
                circle(
                    *center + *axis * (*minor_radius * iso.value.psin()),
                    *axis,
                    r,
                )
            }
        }
        (SurfaceGeometry::Nurbs(n), along_v) => {
            let nurbs = if along_v {
                n.iso_curve_at_u(iso.value)
            } else {
                n.iso_curve_at_v(iso.value)
            };
            let geometry = CurveGeometry::Nurbs(nurbs);
            let (lo, hi) = geometry.parameter_range();
            let ts = crate::geometry::curve::closest_point_in_window(&geometry, &start, lo, hi);
            let te = crate::geometry::curve::closest_point_in_window(&geometry, &end, lo, hi);
            let sliced = geometry.to_nurbs_in_range((ts, te));
            let (t_start, t_end) = sliced.parameter_range();
            Some(CurveOnEdge {
                geometry: CurveGeometry::Nurbs(sliced),
                t_start,
                t_end,
            })
        }
        _ => None,
    }
}

/// The arc of the circle (`center`, `normal`, `radius`) from `start`
/// through `mid` to `end`, as a circle curve whose parameter is its
/// angle, oriented so the arc runs forward.
fn circle_through(
    center: Point3,
    normal: Vec3,
    radius: f64,
    start: Point3,
    mid: Point3,
    end: Point3,
) -> Option<CurveOnEdge> {
    let normal = normal.normalized()?;
    let tau = std::f64::consts::TAU;
    for n in [normal, normal * -1.0] {
        let (e1, e2) = circle_basis(n);
        let angle = |p: Point3| {
            let d = p - center;
            d.dot(&e2).patan2(d.dot(&e1))
        };
        let forward = |from: f64, to: f64| (to - from).rem_euclid(tau);
        let (a0, am, a1) = (angle(start), angle(mid), angle(end));
        let sweep = forward(a0, a1);
        // A closed edge (start = end) sweeps the whole turn.
        let sweep = if sweep <= ISO_FLAT { tau } else { sweep };
        if forward(a0, am) <= sweep {
            return Some(CurveOnEdge {
                geometry: CurveGeometry::Circle {
                    center,
                    normal: n,
                    radius,
                },
                t_start: a0,
                t_end: a0 + sweep,
            });
        }
    }
    None
}
