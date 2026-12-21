//! Component material sense — which way the flag-folded normals face.
//!
//! No per-face orientation witness says which side of a face is
//! MATERIAL: `SurfaceOnFace::orientation` is honest to the loop
//! winding (see `winding_honesty`), but a component's loops may wind
//! either way globally, so the folded normal `flag ? n : -n` is
//! uniformly outward-of-material on some bodies and uniformly inward
//! on others (measured: every face of a served filleted cube folds
//! INWARD — planes with obvious material sides included). The mesher
//! already resolves this with the sign of the folded-normal wedge
//! volume as its final authority; this module makes the same
//! resolution available to any consumer that needs out-of-material
//! directions (the serving footprint repair pushed control points
//! INTO the material for lack of it).

use crate::geometry::surface::SurfaceEval;
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle};

/// Which way a component's flag-folded surface normals face relative
/// to its material.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MaterialSense {
    /// `flag ? n : -n` points OUT of the material.
    FoldedOutward,
    /// `flag ? n : -n` points INTO the material.
    FoldedInward,
}

impl MaterialSense {
    /// Multiplier converting a flag-folded direction into an
    /// out-of-material direction.
    pub fn outward_multiplier(self) -> f64 {
        match self {
            MaterialSense::FoldedOutward => 1.0,
            MaterialSense::FoldedInward => -1.0,
        }
    }
}

/// The grids per face a settled sampled volume doubles through
/// (`BRep::settled_wedge_parts`).
const SETTLE_GRIDS: [usize; 4] = [6, 12, 24, 48];

impl BRep {
    /// Resolve the material sense of the closed component containing
    /// `seed`: the sign of the folded-normal wedge integral
    /// (divergence theorem — positive volume means the folded normals
    /// face outward). Faces are sampled on a coarse grid over their
    /// exact bounded parameter windows with trim-interior
    /// classification, so the estimate honours the served trims; the
    /// magnitude is approximate but the SIGN is what the contract
    /// promises. Requires honest orientation flags (the armed
    /// winding-honesty checks guarantee them on served bodies).
    /// Returns `None` when the component's integral is too small to
    /// call — degenerate, open, or unsampleable geometry.
    pub fn component_material_sense(&self, seed: FaceHandle) -> Option<MaterialSense> {
        // Component = faces reachable over shared edges.
        let mut component = Vec::new();
        let mut visited = std::collections::BTreeSet::new();
        let mut queue = vec![seed];
        while let Some(face) = queue.pop() {
            if !visited.insert(face) {
                continue;
            }
            component.push(face);
            let Some(data) = self.faces.get(face) else {
                continue;
            };
            let Some(outer_loop) = self.loops.get(data.outer_loop) else {
                continue;
            };
            let start = outer_loop.half_edge;
            let mut he = start;
            // Open sheets have loopless (or absent) twins at free
            // rims — no neighbour across that edge.
            while let Some(he_data) = self.half_edges.get(he) {
                if let Some(twin_data) = he_data.mate().and_then(|m| self.half_edges.get(m))
                    && let Some(partner_loop) = self.loops.get(twin_data.loop_)
                {
                    let partner = partner_loop.face;
                    if !visited.contains(&partner) {
                        queue.push(partner);
                    }
                }
                he = he_data.next;
                if he == start {
                    break;
                }
            }
        }

        let wedge = self.folded_wedge_volume(&component)?;
        Some(if wedge > 0.0 {
            MaterialSense::FoldedOutward
        } else {
            MaterialSense::FoldedInward
        })
    }

    /// The folded-normal wedge integral (the enclosed volume, signed)
    /// of the closed face set `faces`: positive when their folded
    /// normals face out of the volume they bound, negative when in.
    /// Sampled as [`BRep::component_material_sense`] describes (a 6 × 6
    /// grid per face, samples within the trim classifier's boundary
    /// band left out), so the magnitude is approximate and the sign is
    /// the contract. `None` when the integral is too small to call (an
    /// open or degenerate set, unsampleable geometry).
    pub fn folded_wedge_volume(&self, faces: &[FaceHandle]) -> Option<f64> {
        let band = self.sense_parametric_band();
        self.wedge_integral(&unsigned(faces), 6, band)
    }

    /// [`BRep::folded_wedge_volume`] sampled finely enough to judge a
    /// body by: a grid of at least 12 × 12 per face, each sample counted by strict
    /// trim containment. Leaving out the samples within the boundary
    /// band drops a margin of every face from the integral, a tenth of
    /// a unit cube's at a 1e-2 tolerance (measured: a cube less a
    /// sphere read −1.08 where it encloses +0.2).
    ///
    /// A shell with a face the grid finds no sample in is not judged:
    /// its term is missing, and the sum's sign is the rest's (a lens two
    /// tolerances deep, honestly wound, read negative because its NURBS
    /// face's window was the whole patch and the grid never landed in
    /// the lens: YW-I 1396).
    ///
    /// The grid is doubled until the reading settles, and a shell whose
    /// reading never does is not judged ([`Self::settled_wedge_parts`]).
    pub fn enclosed_folded_volume(&self, faces: &[FaceHandle]) -> Option<f64> {
        let (wedge, magnitude, unsampled) = self.settled_wedge_parts(&unsigned(faces), 1.0e-12)?;
        if unsampled > 0 {
            return None;
        }
        Self::volume_to_call(wedge, magnitude, Tolerance::default().linear())
    }

    /// [`BRep::enclosed_folded_volume`] of face sides: each face counted
    /// with its sign, +1 where the region lies behind it, −1 where it
    /// lies in front (a closed set of sides bounding one region, read
    /// whichever way each face points).
    pub fn enclosed_signed_volume(&self, sides: &[(FaceHandle, f64)]) -> Option<f64> {
        // Unsettled, the 12 × 12 reading: the enclosed cells and cavity
        // nesting need a sign to place a shell by.
        let (wedge, magnitude, _) = self
            .settled_wedge_parts(sides, 1.0e-12)
            .or_else(|| self.wedge_parts(sides, 12, 1.0e-12))?;
        Self::volume_to_call(wedge, magnitude, Tolerance::default().linear())
    }

    /// [`Self::wedge_parts`] on grids doubling from 6 × 6 per face until
    /// a reading settles: both it and the reading at half its grid sample
    /// every face, agree in sign and differ by at most half of it. The
    /// midpoint rule over each face's parameter box, counting only the
    /// samples inside its trim, is crude on a face covering a sliver of
    /// its box, and a fixed 12 × 12 grid read a 0.0148 lens piece of
    /// three faces as −8.7e-6, its shell inside out (the general glue
    /// declined YF-V 1062; 24, 48 and 96 read 0.017, 0.0146, 0.0147).
    /// A body the coarse readings agree on costs a quarter more than the
    /// 12 × 12 grid alone and reads the same. A reading unsettled at
    /// 48 × 48 is `None`: a shell enclosing next to nothing reads
    /// whatever its samples leave over (a two-face sliver of SW-V 824
    /// read 1.2e-4 at 12, 4.3e-5 at 24, then −2.5e-5, −7.7e-6, −3.9e-6
    /// and −2.8e-6 out to 400 × 400), no sign to judge by.
    fn settled_wedge_parts(
        &self,
        faces: &[(FaceHandle, f64)],
        classify_band: f64,
    ) -> Option<(f64, f64, usize)> {
        let settled = |c: (f64, f64, usize), f: (f64, f64, usize)| {
            c.2 == 0
                && f.2 == 0
                && (c.0 > 0.0) == (f.0 > 0.0)
                && (f.0 - c.0).abs() <= 0.5 * f.0.abs()
        };
        let mut coarse = self.wedge_parts(faces, SETTLE_GRIDS[0], classify_band);
        for &grid in &SETTLE_GRIDS[1..] {
            let fine = self.wedge_parts(faces, grid, classify_band);
            if let (Some(c), Some(f)) = (coarse, fine)
                && settled(c, f)
            {
                return fine;
            }
            coarse = fine;
        }
        None
    }

    /// The volume of a wedge integral, `None` when too small to call
    /// (see [`Self::wedge_integral`]).
    fn volume_to_call(wedge: f64, magnitude: f64, linear: f64) -> Option<f64> {
        let volume = wedge / 3.0;
        (wedge.abs() >= 1e-6 * magnitude && volume.abs() >= linear * linear * linear)
            .then_some(volume)
    }

    /// The trim classifier's parametric boundary band
    /// (`face_trim_classify_uv`).
    fn sense_parametric_band(&self) -> f64 {
        Tolerance::default()
            .parametric_base()
            .max(Tolerance::default().linear())
            .max(1.0e-9)
            * 10.0
    }

    /// The wedge integral over `faces` on a `grid` × `grid` sample grid
    /// per face, a sample counted when the trim classifier with
    /// parametric band `classify_band` reads it interior.
    fn wedge_integral(
        &self,
        faces: &[(FaceHandle, f64)],
        grid: usize,
        classify_band: f64,
    ) -> Option<f64> {
        let (wedge, magnitude, _) = self.wedge_parts(faces, grid, classify_band)?;
        // Indeterminate when the integral cancels to a sliver of its
        // own terms (an open sheet, a degenerate body), or encloses
        // less than a tolerance cube. The floor is relative: an
        // absolute (100 · linear)³ read a 0.34-volume cone as
        // indeterminate at a 1e-2 tolerance.
        // The volume is a third of the wedge integral (the divergence
        // of p is 3): read whole, every magnitude was three times the
        // volume (a unit cube 3.0), which the sign checks never saw.
        Self::volume_to_call(wedge, magnitude, Tolerance::default().linear())
    }

    /// The wedge integral's sum, the sum of its terms' magnitudes, and
    /// how many of `faces` the grid found no sample in (see
    /// [`Self::wedge_integral`]); `None` when nothing was sampled.
    fn wedge_parts(
        &self,
        faces: &[(FaceHandle, f64)],
        grid: usize,
        classify_band: f64,
    ) -> Option<(f64, f64, usize)> {
        // The wedge integral of a closed surface is the same about any
        // centre, but the coarse grid leaves a residual ∫n dA ≠ 0 that
        // the centre multiplies: about the world origin, a thin body
        // far from it reads the residual times its offset (measured: a
        // 0.04-radius bore at x = 0.61 read FoldedInward at two of
        // eight holes and the cell complex kept the plate's outside).
        // About the component's boundary-sample centroid the residual
        // scales with the body, not its placement.
        let centre = {
            let mut sum = crate::geometry::Vec3::new(0.0, 0.0, 0.0);
            let mut count = 0usize;
            for &(face, _) in faces {
                for p in self.face_boundary_sample_points(face, 2) {
                    sum = sum + crate::geometry::Vec3::new(p.x, p.y, p.z);
                    count += 1;
                }
            }
            if count == 0 {
                return None;
            }
            sum * (1.0 / count as f64)
        };
        let mut wedge = 0.0;
        let mut magnitude = 0.0;
        let mut unsampled = 0usize;
        let sampled = self.sample_sides(
            faces,
            grid,
            classify_band,
            &mut unsampled,
            &mut |sign, p, n_da| {
                // p · n dA about the centre (the volume is a third of it).
                let r = p - crate::geometry::Point3::new(centre.x, centre.y, centre.z);
                let contribution = sign * r.dot(&n_da);
                wedge += contribution;
                magnitude += contribution.abs();
            },
        );
        if sampled == 0 {
            return None;
        }
        Some((wedge, magnitude, unsampled))
    }

    /// Visit every interior sample of `faces` on a `grid` × `grid` grid
    /// per face (a sample counted when the trim classifier with
    /// parametric band `classify_band` reads it interior) with the
    /// face's sign, the point, and `n dA` (the folded normal times the
    /// sample's parameter area). Returns the samples visited.
    fn sample_sides(
        &self,
        faces: &[(FaceHandle, f64)],
        grid: usize,
        classify_band: f64,
        unsampled: &mut usize,
        integrand: &mut dyn FnMut(f64, crate::geometry::Point3, crate::geometry::Vec3),
    ) -> usize {
        let band = self.sense_parametric_band();
        let mut sampled = 0usize;
        let mut hit = vec![false; faces.len()];
        for (k, &(face, sign)) in faces.iter().enumerate() {
            let Some(sof) = self.faces.get(face).and_then(|f| f.surface.as_ref()) else {
                continue;
            };
            // Boundary CURVE samples, not just vertices: a min-vertex
            // analytic body (cylinder: two seam vertices, caps: one rim
            // vertex each) collapses every vertex-derived window to zero
            // width, which used to make the whole component unsampleable
            // (None) — the sign contract needs the loop's real extent.
            //
            // The window is the loops' pcurve box where they carry
            // pcurves: the chart the trim is classified in, where a
            // seam's two copies stand a period apart. Projected, both
            // copies read one angle and a pole any angle (measured: a
            // ball face bounded by its seam, both poles inside it, read
            // u in [0, pi] of its period and its volume term a quarter
            // of the truth, so region sense called the shell inside out).
            let ((u0, mut u1), (v0, mut v1)) =
                super::face_uv_window::face_pcurve_uv_window(self, face).unwrap_or_else(|| {
                    let positions = self.face_boundary_sample_points(face, 8);
                    crate::geometry::uv_projection::exact_bounded_parameter_range(
                        &positions,
                        &sof.geometry,
                    )
                });
            if !(u1 - u0).is_finite() || !(v1 - v0).is_finite() {
                continue;
            }
            // A seam-only boundary un-projects to one station on a
            // periodic axis, collapsing that window to zero width —
            // but a face whose boundary lies entirely on the seam IS
            // the full wrap (the 1-face sphere's meridian, a closed
            // torus chart), so the exact window is the full period.
            // "Zero width" is the trim classifier's boundary band: the
            // seam's projections scatter by ulps (measured: a pip
            // sphere's window 2.2e-15 wide, past an ε·period cutoff),
            // and a window inside the band has no interior to sample.
            let (period_u, period_v) =
                crate::geometry::chart::ChartDescriptor::evaluation_periods_of(&sof.geometry);
            //
            // Wider than a period, the window is one period: loops'
            // pcurves may lie on different branches (measured: a ball
            // face of four loops spanning u in [-2.77, 4.87]), and the
            // classifier reads a sample at every period image, so a
            // wider window counts the overlap twice.
            if let Some(p) = period_u
                && ((u1 - u0).abs() < band || u1 - u0 > p)
            {
                u1 = u0 + p;
            }
            if let Some(p) = period_v
                && ((v1 - v0).abs() < band || v1 - v0 > p)
            {
                v1 = v0 + p;
            }
            let du = (u1 - u0) / grid as f64;
            let dv = (v1 - v0) / grid as f64;
            if du.abs() < f64::EPSILON || dv.abs() < f64::EPSILON {
                continue;
            }
            for i in 0..grid {
                for j in 0..grid {
                    let u = u0 + du * (i as f64 + 0.5);
                    let v = v0 + dv * (j as f64 + 0.5);
                    let inside = matches!(
                        self.face_trim_classify_uv_band(
                            face,
                            &sof.geometry,
                            super::self_intersection_trim::UvPointForSense { u, v },
                            classify_band,
                            &|_| false,
                        ),
                        Some(super::self_intersection_trim::TrimContainmentForSense::Interior)
                    );
                    if !inside {
                        continue;
                    }
                    let p = sof.geometry.point_at(u, v);
                    let su = sof.geometry.partial_u(u, v);
                    let sv = sof.geometry.partial_v(u, v);
                    let n = su.cross(&sv);
                    let folded = if sof.orientation { n } else { n * -1.0 };
                    // n dA = folded * du * dv.
                    integrand(sign, p, folded * (du * dv));
                    sampled += 1;
                    hit[k] = true;
                }
            }
        }
        *unsampled += hit.iter().filter(|h| !**h).count();
        sampled
    }

    /// The winding number of `q` about the closed signed face set
    /// `sides` (Gauss: the flux of (p − q) / |p − q|³ over it, over 4π):
    /// about 1 inside the region the sides bound, 0 outside, on a 12 × 12
    /// grid per face; `q` must lie off the faces.
    pub fn winding_about(&self, sides: &[(FaceHandle, f64)], q: crate::geometry::Point3) -> f64 {
        let mut flux = 0.0;
        self.sample_sides(sides, 12, 1.0e-12, &mut 0, &mut |sign, p, n_da| {
            let r = p - q;
            let d = r.dot(&r).sqrt();
            if d > 1e-12 {
                flux += sign * r.dot(&n_da) / (d * d * d);
            }
        });
        flux / (4.0 * std::f64::consts::PI)
    }

    /// The winding number of `q` about `region`'s boundary, every shell
    /// of it read with its sides signed (+1 where the region lies behind
    /// a face, −1 in front): about 1 inside the region, 0 outside it or
    /// in a cavity of it. `q` must lie off the faces.
    pub fn region_winding(
        &self,
        region: crate::topology::RegionHandle,
        q: crate::geometry::Point3,
    ) -> f64 {
        let shells: std::collections::BTreeSet<_> =
            self.region_shells(region).into_iter().collect();
        let sides: Vec<(FaceHandle, f64)> = self
            .faces
            .iter()
            .filter_map(
                |(h, f)| match (shells.contains(&f.back), shells.contains(&f.front)) {
                    (true, false) => Some((h, 1.0)),
                    (false, true) => Some((h, -1.0)),
                    _ => None,
                },
            )
            .collect();
        self.winding_about(&sides, q)
    }
}

impl BRep {
    /// A point of `face`'s interior: of its interior samples on a 6 × 6
    /// grid, the one nearest their mean.
    pub(crate) fn face_interior_sample(&self, face: FaceHandle) -> Option<crate::geometry::Point3> {
        let mut points = Vec::new();
        self.sample_sides(&[(face, 1.0)], 6, 1.0e-12, &mut 0, &mut |_, p, _| {
            points.push(p)
        });
        let n = points.len() as f64;
        let mean = points
            .iter()
            .fold(crate::geometry::Vec3::new(0.0, 0.0, 0.0), |a, p| {
                a + crate::geometry::Vec3::new(p.x, p.y, p.z) * (1.0 / n)
            });
        let mean = crate::geometry::Point3::new(mean.x, mean.y, mean.z);
        points
            .into_iter()
            .min_by(|a, b| a.distance_to(&mean).total_cmp(&b.distance_to(&mean)))
    }
}

/// `faces`, each counted once forward.
fn unsigned(faces: &[FaceHandle]) -> Vec<(FaceHandle, f64)> {
    faces.iter().map(|&f| (f, 1.0)).collect()
}

#[cfg(test)]
#[path = "material_sense_tests.rs"]
mod tests;
