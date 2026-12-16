//! [`Part`]: a validated solid plus its tolerance and feature log.
//!
//! Every operation is non-destructive at the kernel level (kernel
//! entry points take `&BRep` and return new bodies); the Part API
//! preserves that: a failed operation leaves its inputs untouched
//! and returns the kernel's diagnostics inside [`PartError`].

use popkern_blend::{FilletOptions, FilletRadius, FilletSpec, fillet_edges};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use crate::error::PartError;
use crate::feature::FeatureLog;
use crate::select::{EdgeQuery, edge_infos};

/// A solid part: a validated closed BRep, the tolerance it was built
/// with, and the log of features that produced it.
#[derive(Debug, Clone)]
pub struct Part {
    brep: BRep,
    tolerance: Tolerance,
    features: FeatureLog,
    /// Blend reports accumulated across the part's history (like the
    /// feature log): one entry per fillet/chamfer operation, oldest
    /// first, surviving boolean and derive operations as records.
    blend_history: Vec<crate::dressup::BlendReport>,
}

impl Part {
    /// Wrap a kernel body, validating it first. Used by every
    /// feature and available for interop with hand-built bodies.
    ///
    /// # Errors
    ///
    /// [`PartError::Validation`] when the body fails kernel
    /// validation.
    pub fn from_brep(
        brep: BRep,
        tolerance: Tolerance,
        origin: impl Into<String>,
    ) -> Result<Part, PartError> {
        Part::from_validated(brep, tolerance, "import", origin.into())
    }

    pub(crate) fn from_validated(
        brep: BRep,
        tolerance: Tolerance,
        feature: &'static str,
        summary: String,
    ) -> Result<Part, PartError> {
        // An EMPTY body passes structural validation vacuously; a Part
        // is a servable product and must carry geometry (PK-347: a
        // match-all openings selector removed every face and served a
        // 0-face Part clean).
        if brep.faces.is_empty() {
            return Err(PartError::NotApplicable(format!(
                "{feature} produced an empty body (0 faces): {summary}"
            )));
        }
        brep.validate().map_err(|source| PartError::Validation {
            feature: summary.clone(),
            source,
        })?;
        // Serving-boundary curve-surface gate (check 9, PK-165):
        // kernel pipelines may carry transient curve lies mid-rewrite
        // (exempted from the fast validate() path), but a Part is a
        // finished serving — every edge curve must lie on its
        // adjacent surfaces here (this is the gate that exposed the
        // PK-166 fake annulus and the PK-168 chamfer corner fold).
        brep.validate_curve_surface()
            .map_err(|source| PartError::Validation {
                feature: summary.clone(),
                source,
            })?;
        let mut features = FeatureLog::default();
        features.push(feature, summary);
        Ok(Part {
            brep,
            tolerance,
            features,
            blend_history: Vec::new(),
        })
    }

    /// Wrap a blended body: validates, merges the feature log, and
    /// appends the blend report to the part's blend history.
    pub(crate) fn rebuild_after_blend(
        &self,
        brep: BRep,
        summary: String,
        report: crate::dressup::BlendReport,
    ) -> Result<Part, PartError> {
        let mut part = Part::from_validated(brep, self.tolerance, "fillet", summary)?;
        let mut log = self.features.clone();
        log.extend_from(&part.features);
        part.features = log;
        part.blend_history = self.blend_history.clone();
        part.blend_history.push(report);
        Ok(part)
    }

    /// The report from the most recent blend that produced this
    /// part, if any (warnings, corner patch count, measured
    /// continuity evidence).
    pub fn last_blend_report(&self) -> Option<&crate::dressup::BlendReport> {
        self.blend_history.last()
    }

    /// Every blend report in this part's history, oldest first —
    /// the PK-188 continuity-evidence record. Reports survive later
    /// operations as records; their handles are provenance for the
    /// body they were measured on, not live references.
    pub fn blend_reports(&self) -> &[crate::dressup::BlendReport] {
        &self.blend_history
    }

    /// Prepend `parent`'s feature history (and blend history) to
    /// this part's (used by every derived-part constructor).
    pub(crate) fn merge_history_from(&mut self, parent: &Part) {
        let mut log = parent.features().clone();
        log.extend_from(&self.features);
        self.features = log;
        let mut blends = parent.blend_history.clone();
        blends.append(&mut self.blend_history);
        self.blend_history = blends;
    }

    /// The underlying kernel body.
    pub fn brep(&self) -> &BRep {
        &self.brep
    }

    /// The tolerance every operation on this part uses.
    pub fn tolerance(&self) -> Tolerance {
        self.tolerance
    }

    /// The features that produced this part, oldest first.
    pub fn features(&self) -> &FeatureLog {
        &self.features
    }

    /// Face count (convenience for gates and tests).
    pub fn face_count(&self) -> usize {
        self.brep.faces.len()
    }

    /// Edge count (convenience for gates and tests).
    pub fn edge_count(&self) -> usize {
        self.brep.edges.len()
    }

    // ───────────────────── combination ─────────────────────

    /// Boolean union with another part.
    ///
    /// Both parts survive unchanged on failure. Mixed tolerances
    /// take the finer of the two (recorded in the feature log).
    ///
    /// # Errors
    ///
    /// [`PartError::Boolean`] with the kernel diagnostics.
    pub fn union(&self, other: &Part) -> Result<Part, PartError> {
        self.combine(other, popkern_bool::BoolOperation::Union, "union")
    }

    /// Concatenate `other` beside this part into one multi-solid
    /// part, with NO boolean semantics: both bodies keep their own
    /// shells, kissing or overlapping bodies stay separate solids.
    /// The whole-document export/render view — for material merges
    /// use [`Part::union`].
    ///
    /// # Errors
    ///
    /// Returns [`PartError`] if the underlying copy fails.
    pub fn concatenate(&self, other: &Part) -> Result<Part, PartError> {
        let tolerance = finer(self.tolerance, other.tolerance);
        let combined = popkern_bool::concatenate_solids(self.brep.clone(), other.brep.clone())
            .map_err(|source| PartError::Boolean {
                operation: "concatenate",
                source,
            })?;
        Part::from_brep(combined, tolerance, "concatenate")
    }

    /// Boolean subtraction (`self − other`).
    ///
    /// # Errors
    ///
    /// [`PartError::Boolean`] with the kernel diagnostics.
    pub fn subtract(&self, other: &Part) -> Result<Part, PartError> {
        self.combine(other, popkern_bool::BoolOperation::Subtraction, "subtract")
    }

    /// Boolean intersection.
    ///
    /// # Errors
    ///
    /// [`PartError::Boolean`] with the kernel diagnostics.
    pub fn intersect(&self, other: &Part) -> Result<Part, PartError> {
        self.combine(
            other,
            popkern_bool::BoolOperation::Intersection,
            "intersect",
        )
    }

    /// A boolean under explicit [`popkern_bool::BoolOptions`]: with
    /// `NonManifoldPolicy::General`, parts that only touch combine into
    /// one general part instead of declining; under `SplitToManifold`
    /// they are separate parts ([`Part::boolean_bodies_with`]).
    ///
    /// # Errors
    ///
    /// [`PartError::Boolean`] with the kernel diagnostics.
    pub fn boolean_with(
        &self,
        other: &Part,
        op: popkern_bool::BoolOperation,
        options: &popkern_bool::BoolOptions,
    ) -> Result<Part, PartError> {
        let name = match op {
            popkern_bool::BoolOperation::Union => "union",
            popkern_bool::BoolOperation::Subtraction => "subtract",
            popkern_bool::BoolOperation::Intersection => "intersect",
        };
        self.combine_by(other, name, |a, b, tolerance| {
            popkern_bool::boolean_with_options(op, a, b, tolerance, None, options)
        })
    }

    /// The material in exactly one of the two parts (A ⊕ B). Where the
    /// parts overlap, the two differences meet with zero thickness, so
    /// this serves one general part under `NonManifoldPolicy::General`,
    /// or separate parts ([`Part::symmetric_difference_bodies`]) under
    /// `SplitToManifold` (see [`popkern_bool::symmetric_difference`]).
    ///
    /// # Errors
    ///
    /// [`PartError::Boolean`] with the kernel diagnostics.
    pub fn symmetric_difference(
        &self,
        other: &Part,
        options: &popkern_bool::BoolOptions,
    ) -> Result<Part, PartError> {
        self.combine_by(other, "symmetric_difference", |a, b, tolerance| {
            popkern_bool::symmetric_difference(a, b, tolerance, options)
        })
    }

    fn combine(
        &self,
        other: &Part,
        op: popkern_bool::BoolOperation,
        name: &'static str,
    ) -> Result<Part, PartError> {
        self.combine_by(other, name, |a, b, tolerance| {
            popkern_bool::boolean(op, a, b, tolerance, None)
        })
    }

    /// A part from a kernel result `brep` derived from `inputs`: their
    /// feature logs and blend histories carried, the result validated.
    pub(crate) fn derived(
        brep: BRep,
        tolerance: Tolerance,
        name: &'static str,
        inputs: &[&Part],
    ) -> Result<Part, PartError> {
        let summary = format!("{name}: {} input part(s)", inputs.len());
        let mut part = Part::from_validated(brep, tolerance, name, summary)?;
        let mut log = FeatureLog::default();
        for p in inputs {
            log.extend_from(&p.features);
        }
        log.extend_from(&part.features);
        part.features = log;
        part.blend_history = inputs
            .iter()
            .flat_map(|p| p.blend_history.iter().cloned())
            .collect();
        Ok(part)
    }

    fn combine_by(
        &self,
        other: &Part,
        name: &'static str,
        run: impl FnOnce(BRep, BRep, Tolerance) -> Result<BRep, popkern_bool::BoolError>,
    ) -> Result<Part, PartError> {
        let tolerance = finer(self.tolerance, other.tolerance);
        let (result, decisions) = popkern_core::decision::record(|| {
            run(self.brep.clone(), other.brep.clone(), tolerance)
        });
        let result = result.map_err(|source| PartError::Boolean {
            operation: name,
            source,
        })?;
        let mut part = Part::from_validated(
            result,
            tolerance,
            name,
            format!(
                "{name}: {} faces ⊕ {} faces{}",
                self.face_count(),
                other.face_count(),
                crate::feature::sub_tolerance_note(&decisions)
            ),
        )?;
        let mut log = self.features.clone();
        log.extend_from(&other.features);
        log.extend_from(&part.features);
        part.features = log;
        part.blend_history = self
            .blend_history
            .iter()
            .chain(other.blend_history.iter())
            .cloned()
            .collect();
        Ok(part)
    }

    // ───────────────────── dress-up ─────────────────────

    /// Fillet every edge matched by the selector with a constant
    /// radius. All matched edges blend in ONE kernel operation so
    /// chains and their corner blends resolve together.
    ///
    /// ```no_run
    /// # use popkern_part::prelude::*;
    /// # fn f(part: Part) -> Result<Part, PartError> {
    /// part.fillet(0.08, |e| e.circular().or(|e| e.straight().at_height(0.4)))
    /// # }
    /// ```
    ///
    /// # Errors
    ///
    /// [`PartError::EmptySelection`] when the query matches nothing
    /// (unless `.allow_empty()`); [`PartError::Blend`] with the
    /// kernel diagnostics on blend failure.
    pub fn fillet(
        &self,
        radius: f64,
        select: impl FnOnce(EdgeQuery) -> EdgeQuery,
    ) -> Result<Part, PartError> {
        let query = select(EdgeQuery::new());
        let infos = edge_infos(&self.brep);
        let mut edges = query.resolve(&infos);
        let selection = query.describe();
        // Seam edges (same face on both sides) can never blend —
        // drop them from the selection rather than failing the
        // whole operation, and record the skip.
        let seams: popkern_math::hash::FastHashSet<_> = infos
            .iter()
            .filter(|i| i.is_seam)
            .map(|i| i.handle)
            .collect();
        let skipped_seams = edges.iter().filter(|e| seams.contains(e)).count();
        edges.retain(|e| !seams.contains(e));
        if edges.is_empty() {
            if query.empty_permitted() {
                let mut part = self.clone();
                part.features
                    .push("fillet", format!("no-op (empty selection): {selection}"));
                return Ok(part);
            }
            return Err(PartError::EmptySelection {
                selection,
                entity: "edges",
                available: infos.len(),
            });
        }
        let specs: Vec<FilletSpec> = edges
            .iter()
            .map(|&edge| FilletSpec {
                edge,
                radius: FilletRadius::Constant(radius),
            })
            .collect();
        let options = FilletOptions::default();
        let pre_faces: std::collections::BTreeSet<_> = self.brep.faces.keys().collect();
        let result =
            fillet_edges(&self.brep, &specs, &options, self.tolerance, None).map_err(|source| {
                PartError::Blend {
                    selection: selection.clone(),
                    source,
                }
            })?;
        let seam_note = if skipped_seams > 0 {
            format!(" (skipped {skipped_seams} seam edges)")
        } else {
            String::new()
        };
        let evidence =
            crate::dressup::measure_blend_evidence(&result.brep, &pre_faces, options.continuity);
        let report = crate::dressup::BlendReport {
            edges_blended: edges.len(),
            warnings: result
                .edge_warnings
                .iter()
                .map(|(eh, w)| format!("{eh:?}: {w:?}"))
                .collect(),
            corner_patches: result.corner_patches.len(),
            requested_continuity: options.continuity,
            continuity: Some(evidence),
        };
        self.rebuild_after_blend(
            result.brep,
            format!(
                "radius {radius} on {} edges: {selection}{seam_note}",
                edges.len()
            ),
            report,
        )
    }

    // ───────────────────── interrogation & gates ─────────────────────

    /// Tessellate the part.
    ///
    /// # Errors
    ///
    /// [`PartError::Mesh`] when tessellation fails.
    pub fn mesh(
        &self,
        options: &popkern_mesh::TessellationOptions,
    ) -> Result<popkern_mesh::TriMesh, PartError> {
        popkern_mesh::tessellate(&self.brep, options).map_err(|source| PartError::Mesh { source })
    }

    /// The tessellation the gates and mesh exports use: the display
    /// preset (the default chord plus the 12° facet-angle bound), the
    /// mesh popkern live shows. The default options alone chord an
    /// absolute 0.005 (5 mm): a millimetre part meshed at it is chorded
    /// coarser than its features (a die's 2.1 mm pip dimples took the
    /// minimum subdivisions and the welded mesh opened 64 edges), and a
    /// chord bound by the part's size instead opened 7408 on a pipe ring
    /// (PK-839: the mesher's coarse- and fine-chord seams). The facet
    /// bound sizes facets by curvature at every scale.
    pub fn gate_tessellation(&self) -> popkern_mesh::TessellationOptions {
        popkern_mesh::TessellationOptions::display()
    }

    /// Count of open (single-use) edges in the welded gate mesh
    /// ([`Part::gate_tessellation`]) — 0 means watertight.
    ///
    /// # Errors
    ///
    /// [`PartError::Mesh`] when tessellation fails.
    pub fn open_edge_count(&self) -> Result<usize, PartError> {
        let mesh = self.mesh(&self.gate_tessellation())?;
        Ok(popkern_mesh::welded_open_edges(&mesh))
    }

    /// Watertightness gate: error unless the tessellated part has
    /// zero open mesh edges. Returns `self` for chaining.
    ///
    /// # Errors
    ///
    /// [`PartError::NotWatertight`] with the open-edge count.
    pub fn assert_watertight(self) -> Result<Part, PartError> {
        let open_edges = self.open_edge_count()?;
        if open_edges != 0 {
            return Err(PartError::NotWatertight { open_edges });
        }
        Ok(self)
    }

    /// Export the tessellated part as Wavefront OBJ.
    ///
    /// # Errors
    ///
    /// [`PartError::Mesh`] on tessellation failure; [`PartError::Io`]
    /// on write failure.
    pub fn export_obj(&self, path: impl AsRef<std::path::Path>) -> Result<(), PartError> {
        let path = path.as_ref();
        let mesh = self.mesh(&self.gate_tessellation())?;
        let file = std::fs::File::create(path).map_err(|e| {
            PartError::NotApplicable(format!("cannot create '{}': {e}", path.display()))
        })?;
        let mut writer = std::io::BufWriter::new(file);
        popkern_mesh::export_obj(&mesh, &mut writer).map_err(|source| PartError::Mesh { source })
    }

    /// Export the tessellated part as STL (binary by default).
    ///
    /// # Errors
    ///
    /// [`PartError::Mesh`] on tessellation or write failure.
    pub fn export_stl(&self, path: impl AsRef<std::path::Path>) -> Result<(), PartError> {
        let path = path.as_ref();
        let mesh = self.mesh(&self.gate_tessellation())?;
        popkern_mesh::export_stl(&mesh, path, true).map_err(|source| PartError::Mesh { source })
    }
}

/// The finer (smaller linear value) of two tolerances.
pub(crate) fn finer(a: Tolerance, b: Tolerance) -> Tolerance {
    if a.linear() <= b.linear() { a } else { b }
}
