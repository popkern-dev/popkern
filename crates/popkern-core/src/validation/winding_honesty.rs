//! Winding-flag honesty audit — the adjacent-face consistency half of
//! check 7 that `validate_face_orientation` defers.
//!
//! The manifold contract every flag consumer rests on (edge convexity
//! classification, mesher triangle winding, STEP `same_sense`) is the
//! interior-left rule: walking a face's own half-edges with the
//! flag-folded surface normal up, the face interior lies on the LEFT.
//! Equivalently: the outer loop traversed in topological order winds
//! counter-clockwise in UV exactly when the stored orientation flag is
//! `true`. A face violating this is *flag-dishonest*: its mesh
//! normals/winding come out mirrored against its neighbours, its
//! measured volume contribution flips sign, and classifiers that fold
//! the flag mirror their into-face frames (the PK-238 wrong-branch
//! class). This module measures the invariant; it does not repair.

use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, HalfEdgeHandle};

#[path = "winding_honesty_samples.rs"]
pub(super) mod samples;
use samples::{push_unwrapped, sample_fractions};

/// Per-face verdict from [`BRep::audit_winding_honesty`].
#[derive(Debug, Clone)]
pub struct FaceWindingHonesty {
    /// The audited face.
    pub face: FaceHandle,
    /// Signed UV area of the outer loop traversed in topological
    /// order (shoelace over the pcurve polygon, periodic-unwrapped).
    /// Positive = counter-clockwise in UV.
    pub signed_uv_area: f64,
    /// The stored orientation flag.
    pub orientation: bool,
    /// `Some(true)` when the flag agrees with the loop winding,
    /// `Some(false)` when it contradicts it, `None` when the loop
    /// could not be measured (see `reason`).
    pub honest: Option<bool>,
    /// Why the verdict is indeterminate; empty when determinate.
    pub reason: &'static str,
}

impl BRep {
    /// Measure winding-flag honesty for every face carrying surface
    /// geometry. Faces without a surface are skipped entirely;
    /// faces whose outer loop cannot be polygonized (missing
    /// pcurves, degenerate UV area) report an indeterminate verdict
    /// with the reason recorded. Uses each face's own pcurves at
    /// their stored tolerance — no global state.
    pub fn audit_winding_honesty(&self) -> Vec<FaceWindingHonesty> {
        let mut out = self.audit_winding_tier1();
        self.resolve_by_tangency_witness(&mut out);
        out
    }

    fn audit_winding_tier1(&self) -> Vec<FaceWindingHonesty> {
        self.faces
            .keys()
            .filter_map(|face| self.face_winding_tier1(face))
            .collect()
    }

    /// One face's first-tier verdict (its outer loop's measured
    /// winding, or the pole-side witness); `None` for a missing face
    /// or one without a surface.
    pub(super) fn face_winding_tier1(&self, face: FaceHandle) -> Option<FaceWindingHonesty> {
        let sof = self.faces.get(face)?.surface.as_ref()?;
        let verdict = match self.outer_loop_signed_uv_area(face, &sof.geometry) {
            Ok(area) => {
                // Degeneracy floor: perimeter-relative, so a
                // seam-spine loop (net-zero enclosed area at any
                // chart scale — e.g. a full sphere wall) reads
                // indeterminate instead of amplifying roundoff
                // into a verdict. Honest loops sit near the
                // isoperimetric scale (perimeter/4)^2, ~1e10x
                // above this floor.
                let degenerate = area.is_degenerate();
                FaceWindingHonesty {
                    face,
                    signed_uv_area: area.signed,
                    orientation: sof.orientation,
                    honest: if degenerate {
                        None
                    } else {
                        Some((area.signed > 0.0) == sof.orientation)
                    },
                    reason: if degenerate { "degenerate-uv-area" } else { "" },
                }
            }
            Err(reason) => {
                // Pole loops: the face's own holes, then the pole-side
                // witness (PK-882).
                let by_hole = self.hole_witness(face, &sof.geometry, sof.orientation);
                let witness = by_hole.or_else(|| {
                    reason
                        .starts_with("singular-")
                        .then(|| self.singular_side_witness(face, &sof.geometry, sof.orientation))
                        .flatten()
                });
                FaceWindingHonesty {
                    face,
                    signed_uv_area: 0.0,
                    orientation: sof.orientation,
                    honest: witness,
                    reason: if by_hole.is_some() {
                        "hole-witness"
                    } else if witness.is_some() {
                        "singular-side-witness"
                    } else {
                        reason
                    },
                }
            }
        };
        Some(verdict)
    }

    /// Second tier: resolve tier-1-indeterminate faces by their edges with
    /// faces that HAVE a verdict. With both flags honest, the faces'
    /// interiors `a` and folded normals `n` at an edge satisfy
    /// `a₁·a₂ = −n₁·n₂`, smooth across it or not, so every edge whose
    /// sides can be read votes, and the majority decides. A face with no
    /// near-tangent neighbour keeps its authored flag. Iterates to a
    /// fixpoint so chains of deferred faces resolve through their first
    /// anchored member.
    pub(super) fn resolve_by_tangency_witness(&self, verdicts: &mut [FaceWindingHonesty]) {
        const WITNESS_FLOOR: f64 = 0.9;
        for _ in 0..verdicts.len() {
            let known: std::collections::BTreeMap<FaceHandle, bool> = verdicts
                .iter()
                .filter_map(|v| v.honest.map(|h| (v.face, h)))
                .collect();
            let mut changed = false;
            for v in verdicts.iter_mut() {
                if v.honest.is_some() {
                    continue;
                }
                let Some((dot, votes)) = self.edge_votes(v.face, &known) else {
                    continue;
                };
                if dot < WITNESS_FLOOR || votes == 0 {
                    continue;
                }
                v.honest = Some(votes > 0);
                v.reason = "tangency-witness";
                changed = true;
            }
            if !changed {
                break;
            }
        }
    }

    /// The votes of `face`'s outer edges with neighbours of known verdict,
    /// one each way, read at edge midpoints: the greatest |cos| between
    /// folded normals at a voting edge, and the votes that the face's flag
    /// is honest less those that it is not. The most tangent edge alone
    /// decided before, and one misread beside a tangent crossing turned a
    /// ball less a cone inside out against four others (generated corpus
    /// CS-V 7051, PK-1397).
    fn edge_votes(
        &self,
        face: FaceHandle,
        known: &std::collections::BTreeMap<FaceHandle, bool>,
    ) -> Option<(f64, i32)> {
        let folded_at =
            |f: FaceHandle, p: &crate::geometry::Point3| -> Option<crate::geometry::Vec3> {
                let sof = self.faces.get(f)?.surface.as_ref()?;
                let eval = &sof.geometry as &dyn SurfaceEval;
                let (u, v) = eval.closest_point(p)?;
                let n = eval.normal_at(u, v).normalized()?;
                Some(n * if sof.orientation { 1.0 } else { -1.0 })
            };
        let outer = self.faces.get(face)?.outer_loop;
        let start = self.loops.get(outer)?.half_edge;
        let mut tally: Option<(f64, i32)> = None;
        let mut cur = start;
        for _ in 0..self.half_edges.len() + 1 {
            let he = self.half_edges.get(cur)?;
            let twin = he.mate().and_then(|m| self.half_edges.get(m))?;
            let neighbour = self.loops.get(twin.loop_)?.face;
            if neighbour != face
                && let Some(&neighbour_honest) = known.get(&neighbour)
            {
                // Sample ON the edge curve when one exists: a vertex
                // chord midpoint can sag off strongly curved trims
                // and closest_point then projects to the wrong sheet
                // (a small-tube torus chord lands past the inner
                // equator), inverting the witness normal.
                let mid = match self.edges.get(he.edge).and_then(|e| e.curve.as_ref()) {
                    Some(curve) => {
                        use crate::geometry::CurveEval;
                        curve.geometry.point_at((curve.t_start + curve.t_end) * 0.5)
                    }
                    None => {
                        let p0 = self.vertices.get(he.origin)?.position;
                        let p1 = self.vertices.get(twin.origin)?.position;
                        crate::geometry::Point3::new(
                            (p0.x + p1.x) * 0.5,
                            (p0.y + p1.y) * 0.5,
                            (p0.z + p1.z) * 0.5,
                        )
                    }
                };
                if let (Some(nf), Some(nn)) = (folded_at(face, &mid), folded_at(neighbour, &mid))
                    && let Some(opposite) = self.opposite_sides_at(face, neighbour, he.edge, &mid)
                {
                    let dot = nf.dot(&nn);
                    let agree = (dot > 0.0) == opposite;
                    let vote = if agree == neighbour_honest { 1 } else { -1 };
                    let (most, votes) = tally.unwrap_or((0.0, 0));
                    tally = Some((dot.abs().max(most), votes + vote));
                }
            }
            cur = he.next;
            if cur == start {
                break;
            }
        }
        tally
    }

    /// Collecting validation form of the winding-honesty audit: one
    /// [`ValidationError::WindingDishonest`] per face whose stored
    /// flag contradicts its measured outer-loop winding (the armed
    /// adjacent-face-consistency half of check 7 — PK-245).
    /// Indeterminate verdicts (unmeasurable loops with no tangency
    /// witness) are not errors. Serving boundaries arm this via
    /// [`BRep::validate_all`]; mid-pipeline states may legitimately
    /// carry transient dishonesty that operator tails reconcile, so
    /// the fast [`BRep::validate`] path does not include it.
    pub fn validate_winding_honesty_all(&self) -> Vec<crate::error::ValidationError> {
        self.audit_winding_honesty()
            .into_iter()
            .filter(|v| v.honest == Some(false))
            .map(|v| crate::error::ValidationError::WindingDishonest {
                face: v.face,
                signed_uv_area: v.signed_uv_area,
                orientation: v.orientation,
            })
            .collect()
    }

    /// Faces whose stored orientation flag contradicts their outer
    /// loop's UV winding. Convenience filter over
    /// [`BRep::audit_winding_honesty`].
    pub fn dishonest_winding_faces(&self) -> Vec<FaceHandle> {
        self.audit_winding_honesty()
            .into_iter()
            .filter(|v| v.honest == Some(false))
            .map(|v| v.face)
            .collect()
    }

    /// Derive every measurable face's orientation flag from the
    /// audit verdict: the flag is redundant state (a function of
    /// loop winding and surface geometry), so at a serving boundary
    /// — after pcurves are finalized — the honest value is set
    /// directly rather than trusted from the author. Faces whose
    /// verdict is indeterminate (no confident winding or tangency
    /// evidence) keep their authored flag. Returns the number of
    /// flags flipped. Iterates because flipping a winding-dishonest
    /// face changes the tangency evidence available to its
    /// pole-degenerate neighbours.
    pub fn reconcile_orientation_flags(&mut self) -> usize {
        self.reconcile_orientation_flags_where(|_, _| true)
    }

    /// [`BRep::reconcile_orientation_flags`] restricted to the faces
    /// `eligible` admits; the others keep their authored flag whatever
    /// the audit says. A serving boundary uses this where the audit's
    /// premise fails for a class of faces: on a CLOSED surface (sphere,
    /// torus) a loop bounds two regions, both bounded, so its chart
    /// winding cannot tell a dishonest flag from a face that is the
    /// other region (measured: an imported sphere minus a cap clear of
    /// both poles was "reconciled" into the cap; PK-646).
    pub fn reconcile_orientation_flags_where(
        &mut self,
        eligible: impl Fn(&BRep, FaceHandle) -> bool,
    ) -> usize {
        let mut flipped = 0;
        for _ in 0..4 {
            let dishonest: Vec<FaceHandle> = self
                .dishonest_winding_faces()
                .into_iter()
                .filter(|&face| eligible(self, face))
                .collect();
            if dishonest.is_empty() {
                break;
            }
            for face in dishonest {
                if let Some(sof) = self.face_mut(face).and_then(|f| f.surface.as_mut()) {
                    sof.orientation = !sof.orientation;
                    flipped += 1;
                }
            }
        }
        flipped
    }

    fn outer_loop_signed_uv_area(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
    ) -> Result<SignedUvArea, &'static str> {
        let outer = self.faces.get(face).ok_or("missing-face")?.outer_loop;
        self.loop_signed_uv_area(outer, surface)
    }

    /// Signed UV area + perimeter of one loop's pcurve polygon,
    /// traversed in topological order (periodic-unwrapped shoelace).
    /// Shared between the winding-honesty audit, the loop-winding
    /// repair postcondition of pcurve recompute, and downstream
    /// consumers that need the MEASURED chart winding (the shell join
    /// classifier's into-face rule — pole-touching charts can be
    /// legally wound against their orientation flag, so the flag is
    /// not a winding witness).
    ///
    /// # Errors
    ///
    /// Chart-validity guards return a static reason when the loop has
    /// no meaningful UV winding (pole-touching or non-closing charts).
    pub fn loop_signed_uv_area(
        &self,
        loop_handle: crate::topology::LoopHandle,
        surface: &SurfaceGeometry,
    ) -> Result<SignedUvArea, &'static str> {
        let start = self
            .loops
            .get(loop_handle)
            .ok_or("missing-outer-loop")?
            .half_edge;
        let (period_u, period_v) =
            crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        let mut polygon: Vec<(f64, f64)> = Vec::new();
        let mut cur = start;
        for _ in 0..self.half_edges.len() + 1 {
            let samples = self.half_edge_uv_samples(cur, surface)?;
            for uv in samples {
                push_unwrapped(&mut polygon, uv, period_u, period_v);
            }
            cur = self.half_edges.get(cur).ok_or("missing-half-edge")?.next;
            if cur == start {
                break;
            }
        }
        if polygon.len() < 3 {
            return Err("loop-under-3-points");
        }
        // Chart-validity guards. A loop that encircles or touches a
        // parameterization pole has no meaningful UV winding: the
        // unwrapped polygon fails to close across a period (polar-cap
        // loops), or samples at the pole carry arbitrary u (measured:
        // a vertex-blend sphere cap whose corner vertex IS the chart
        // pole read a spurious −2.19π area). Such faces defer to the
        // tangency-witness tier.
        let (first, last) = (polygon[0], polygon[polygon.len() - 1]);
        let wraps =
            |gap: f64, period: Option<f64>| period.is_some_and(|p| p > 0.0 && gap.abs() > 0.25 * p);
        if wraps(first.0 - last.0, period_u) || wraps(first.1 - last.1, period_v) {
            return Err("singular-encircling-loop");
        }
        // A sample at a singular row (asked of the chart service in space,
        // within the linear tolerance of a row's point; read by the
        // normal's length against the loop's median, a point a fixed
        // fraction of the radius off a pole read as on it at any scale).
        let descriptor =
            crate::geometry::chart::ChartDescriptor::of(surface, &Tolerance::default());
        if !descriptor.singular_rows.is_empty()
            && polygon.iter().any(|&(u, v)| {
                crate::geometry::chart::ops::singular_point_near(
                    &descriptor,
                    &surface.point_at(u, v),
                    Tolerance::default().linear(),
                )
                .is_some()
            })
        {
            return Err("singular-touching-loop");
        }
        let mut signed = 0.0;
        let mut perimeter = 0.0;
        for i in 0..polygon.len() {
            let (u0, v0) = polygon[i];
            let (u1, v1) = polygon[(i + 1) % polygon.len()];
            signed += (u0 * v1 - u1 * v0) * 0.5;
            perimeter += ((u1 - u0).powi(2) + (v1 - v0).powi(2)).sqrt();
        }
        if !signed.is_finite() {
            return Err("non-finite-uv-samples");
        }
        Ok(SignedUvArea { signed, perimeter })
    }

    /// UV samples along one half-edge's pcurve, oriented in the
    /// half-edge's own traversal direction. There is no repo-wide
    /// pcurve direction contract, so the direction is verified
    /// against the half-edge's vertex positions through the surface
    /// (the same witness `classify_convexity` uses).
    pub(crate) fn half_edge_uv_samples(
        &self,
        half_edge: HalfEdgeHandle,
        surface: &SurfaceGeometry,
    ) -> Result<Vec<(f64, f64)>, &'static str> {
        let he = self.half_edges.get(half_edge).ok_or("missing-half-edge")?;
        let pcurve = he.pcurve.as_ref().ok_or("missing-pcurve")?;
        let (t0, t1) = pcurve.parameter_range();
        if !(t0.is_finite() && t1.is_finite()) {
            return Err("unbounded-pcurve");
        }
        let origin = self
            .vertices
            .get(he.origin)
            .ok_or("missing-vertex")?
            .position;
        let dest_handle = he
            .mate()
            .and_then(|m| self.half_edges.get(m))
            .ok_or("missing-twin")?
            .origin;
        let dest = self
            .vertices
            .get(dest_handle)
            .ok_or("missing-vertex")?
            .position;
        let uv_start = pcurve.point_at(t0);
        let q_start = surface.point_at(uv_start.x, uv_start.y);
        // Zero-length edges contribute nothing either way; sample
        // forward. Otherwise reverse when the pcurve's start maps
        // nearer the half-edge's destination than its origin.
        let reversed = q_start.distance_to(&dest) + 1.0e-12 < q_start.distance_to(&origin);
        // A straight pcurve (a UV line, or a two-point degree-1 NURBS)
        // on an APERIODIC chart contributes its chord: interior samples
        // on it add nothing to the shoelace sum and its length to the
        // perimeter is the chord's. Its ends alone (PK-804: the
        // whole-body audit sampled eight points per half-edge of every
        // face, every boolean). Periodic charts keep the samples: the
        // unwrap needs steps under half a period (a full-period rim
        // line's ends alone would read as one branch shift).
        let (period_u, period_v) =
            crate::geometry::chart::ChartDescriptor::evaluation_periods_of(surface);
        let straight = period_u.is_none()
            && period_v.is_none()
            && match &pcurve.geometry {
                crate::geometry::pcurve::PcurveGeometry::Linear { .. } => true,
                crate::geometry::pcurve::PcurveGeometry::Nurbs(n) => {
                    n.degree == 1 && n.control_points.len() == 2
                }
                _ => false,
            };
        if straight {
            let (a, b) = (pcurve.point_at(t0), pcurve.point_at(t1));
            if !(a.x.is_finite() && a.y.is_finite() && b.x.is_finite() && b.y.is_finite()) {
                return Err("non-finite-uv-samples");
            }
            return Ok(if reversed {
                vec![(b.x, b.y), (a.x, a.y)]
            } else {
                vec![(a.x, a.y), (b.x, b.y)]
            });
        }
        let mut fractions = sample_fractions(pcurve, (t0, t1), (period_u, period_v));
        if reversed {
            fractions.reverse();
        }
        let mut samples = Vec::with_capacity(fractions.len());
        for frac in fractions {
            let uv = pcurve.point_at(t0 + (t1 - t0) * frac);
            if !(uv.x.is_finite() && uv.y.is_finite()) {
                return Err("non-finite-uv-samples");
            }
            samples.push((uv.x, uv.y));
        }
        Ok(samples)
    }
}

/// Signed UV area and perimeter of a polygonized loop.
pub struct SignedUvArea {
    /// Shoelace area; positive = counter-clockwise in UV.
    pub signed: f64,
    /// Polygon perimeter, for the perimeter-relative degeneracy floor.
    pub perimeter: f64,
}

impl SignedUvArea {
    /// Whether the loop encloses no area to read a winding from: under
    /// the perimeter-relative floor `perimeter² · 1e-12` (scale-free in
    /// the chart; an honest loop sits near `(perimeter / 4)²`, about
    /// 1e10 times above it). A seam-spine loop or a run out and back
    /// along one path reads here, its sign roundoff.
    pub fn is_degenerate(&self) -> bool {
        self.signed.abs() <= self.perimeter.powi(2) * 1.0e-12
    }
}

#[cfg(test)]
#[path = "winding_honesty_tests.rs"]
mod winding_honesty_tests;
