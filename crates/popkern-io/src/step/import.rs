//! Public STEP import API.
//!
//! The main entry points are [`import_step`] (from bytes) and [`import_step_file`]
//! (from a filesystem path). Both return a [`StepImportResult`] containing the
//! imported [`StepDocument`] and a diagnostic log.

use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;

use crate::error::IoError;
use crate::step::diagnostics::{DiagnosticLog, Phase};
use crate::step::document::{OpaqueBag, ShapeRepKind, StepDocument, UnitContext};
use crate::step::healing::{HealingLevel, run_healing};
use crate::step::mapping::geometry::GeometryCache;
use crate::step::mapping::presentation::map_presentation;
use crate::step::mapping::product::map_products;
use crate::step::mapping::topology::map_brep_solids;
use crate::step::parser::entities::parse_step_file;
use crate::step::parser::graph::EntityGraph;

/// Options controlling how a STEP file is imported.
#[derive(Debug, Clone)]
pub struct StepImportOptions {
    /// Which shape representation kind to prefer.
    pub preferred_rep: ShapeRepKind,
    /// Optional filter: only import products whose name matches one of these.
    pub product_filter: Option<Vec<String>>,
    /// How aggressively to heal the imported model.
    pub healing: HealingLevel,
    /// How a shell that touches itself imports: its manifold pieces as
    /// separate bodies (the default) or one general body.
    pub non_manifold: crate::step::import_general::StepNonManifold,
}

impl Default for StepImportOptions {
    fn default() -> Self {
        Self {
            preferred_rep: ShapeRepKind::AdvancedBrep,
            product_filter: None,
            healing: HealingLevel::Basic,
            non_manifold: crate::step::import_general::StepNonManifold::Pieces,
        }
    }
}

/// Result of a STEP import operation.
pub struct StepImportResult {
    /// The imported document containing products, shapes, and metadata.
    pub document: StepDocument,
    /// Diagnostic log with warnings and errors from all pipeline phases.
    pub diagnostics: DiagnosticLog,
}

/// The bodies the operation returns keep their check reports
/// (`popkern_core::kept_report!`, FD2 S3).
impl popkern_core::validation::report::CarriesBodies for StepImportResult {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut popkern_core::topology::BRep)) {
        for product in &mut self.document.products {
            for shape in &mut product.shapes {
                for solid in &mut std::sync::Arc::make_mut(shape).solids {
                    visit(solid);
                }
            }
        }
    }
}

/// Import a STEP file from raw bytes.
///
/// Runs the full import pipeline: parse → resolve → map → heal.
///
/// # Errors
///
/// Returns [`IoError`] if parsing fails entirely or the file is not a valid
/// Part 21 file. Partial failures (individual entities that cannot be mapped)
/// are reported as diagnostics rather than hard errors.
pub fn import_step(data: &[u8], options: &StepImportOptions) -> Result<StepImportResult, IoError> {
    popkern_core::kept_report!(made {
        let mut log = DiagnosticLog::new();

        // Parse
        let parse_result = parse_step_file(data).map_err(|e| IoError::Parse {
            line: 0,
            col: 0,
            message: e,
        })?;

        for err in &parse_result.parse_errors {
            log.warn(
                Phase::Parse,
                None,
                format!("offset {}: {}", err.offset, err.message),
            );
        }

        // Build entity graph
        let graph = EntityGraph::build(parse_result.entities, &mut log);

        // The file's units: geometry is mapped in them, angles converted at
        // the source and lengths converted once the document is mapped.
        let units = crate::step::mapping::units::resolve_file_units(&graph, &mut log);

        // The kernel's resolution, in the file's units (geometry maps in
        // them and is scaled once the document is mapped). Geometry maps at
        // the strict resolution (file pcurves and edges must meet it to be
        // used as written; otherwise they are rebuilt); the file's
        // uncertainty, when looser, is the precision its writer guarantees
        // and is honoured only where it RESCUES data: a vertex within it of
        // its curve end is that end, and an edge end gap within it is
        // recorded as that edge's tolerance (PK-639). Used as the mapping
        // tolerance it accepted OCC's 2e-3 pcurves over exact rebuilt ones
        // (offset_bracket: seven seams G0 -> open). A file never sets the
        // resolution (docs/architecture/fixed-resolution.md).
        let kernel_per_length = units.mm_per_length * crate::step::mapping::units::KERNEL_PER_MM;
        let default_linear = Tolerance::default().linear() / kernel_per_length;
        // The file's declared uncertainty (file units), kept for the
        // document's context (tolerant-modeling-foundations T5).
        let file_uncertainty =
            crate::step::import_uncertainty::extract_step_uncertainty(&graph, units.mm_per_length);
        let allowance = file_uncertainty.map_or(default_linear, |u| u.max(default_linear));
        if allowance > default_linear {
            log.warn(
                Phase::MapTopology,
                None,
                format!(
                    "trim allowance widened to the file's uncertainty {:.2e} m",
                    allowance * kernel_per_length
                ),
            );
        }
        let tolerance = Tolerance::default().with_linear(default_linear);

        // Map geometry + topology
        let mut geo_cache = GeometryCache::new(&graph);
        geo_cache.set_radians_per_angle(units.radians_per_angle);
        geo_cache.set_trim_allowance(allowance);
        geo_cache.set_general_shells(
            options.non_manifold == crate::step::import_general::StepNonManifold::General,
        );
        let mut brep_solids = map_brep_solids(&graph, &mut geo_cache, &mut log, tolerance);
        // Into metres before healing: every later stage reads the kernel's
        // resolution, which is the file's only in metres.
        if kernel_per_length != 1.0 {
            for (_, brep) in brep_solids.iter_mut() {
                match crate::step::mapping::units::solid_to_kernel(brep, kernel_per_length) {
                    Ok(scaled) => *brep = scaled,
                    Err(e) => log.error(
                        Phase::MapGeometry,
                        None,
                        format!("length unit conversion failed for a solid: {e}"),
                    ),
                }
            }
        }

        // Healing
        let mut solids_only: Vec<_> = brep_solids.iter().map(|(_, b)| b.clone()).collect();
        let heal_log = log.clone();
        run_healing(&mut solids_only, &heal_log, options.healing, &mut log)?;
        // Put healed solids back and measure edge deviations for precision tracking
        for (i, (id, brep)) in brep_solids.iter_mut().enumerate() {
            if let Some(healed) = solids_only.get(i) {
                *brep = healed.clone();
            }
            // Faces whose half-edges carry no pcurve (writers that omit
            // them, or whose pcurves the mapper could not use) tessellate
            // their boundaries face by face, and neighbouring faces' samples
            // never meet: measured, the plain imported unit cube carried 24
            // open mesh edges. Synthesize the missing pcurves by projecting
            // each edge onto its face, so every face samples a shared edge
            // the same way (PK-636); recorded, never silent.
            let missing = brep
                .half_edges
                .values()
                .filter(|h| h.pcurve.is_none())
                .count();
            if missing > 0 {
                let synthesized = brep.recompute_pcurves_where_missing();
                let left = brep
                    .half_edges
                    .values()
                    .filter(|h| h.pcurve.is_none())
                    .count();
                log.warn(
                    Phase::MapTopology,
                    Some(*id),
                    format!(
                        "synthesized {} missing pcurve(s) by projection ({left} left{})",
                        missing - left,
                        synthesized
                            .err()
                            .map(|e| format!("; {e}"))
                            .unwrap_or_default()
                    ),
                );
            }
            // A whole ball or torus bounded by no edge gets its seams
            // (import_whole_surface). Edges through a sphere pole split
            // there (import_singular_split);
            // closed NURBS bands bounded by their rims alone get the seam
            // their chart needs (import_missing_seam)
            crate::step::import_whole_surface::seam_whole_faces(brep, &mut log);
            crate::step::import_singular_split::split_edges_at_chart_singularities(brep, &mut log);
            crate::step::import_missing_seam::add_missing_seams(brep, &mut log);
            crate::step::import_ring_seam::seam_ring_faces(brep, &mut log);
            // A seam's two uses read a file's pcurves alike where both of
            // its ends are one vertex (OpenCASCADE's torus: two seam circles
            // through one vertex): both took the seam's first pcurve and the
            // loop held no chart area. Whole-period shifts make each loop
            // chain round its chart, image-preserving (PK-1413); recorded.
            let mark = brep.journal_mark();
            let faces: Vec<_> = brep.faces.keys().collect();
            brep.normalize_loop_chart_continuity(&faces);
            let lifted = brep.changes_since(&mark).fins.len();
            if lifted > 0 {
                log.warn(
                    Phase::MapTopology,
                    Some(*id),
                    format!(
                        "{lifted} pcurve(s) moved whole periods to chain their loops in the chart"
                    ),
                );
            }
            // A ball face from pole to pole reads as either side of its
            // loop; its sense says which (PK-1470).
            let turned = brep.turn_loops_to_their_side(&Tolerance::default());
            for face in turned {
                log.warn(
                    Phase::MapTopology,
                    Some(*id),
                    format!("face {face:?}: its loop read round the side its sense names"),
                );
            }
            // Deviations are measured once every half-edge has its pcurve:
            // an edge without one measures zero, so measuring first left
            // the synthesized edges' file imprecision untracked and part
            // validation refused them (measured: hose-fitting, vaccase,
            // weldment bodies off by 6e-5 to 4e-4).
            crate::step::import_precision::measure_import_deviations(
                brep,
                allowance * kernel_per_length,
                &mut log,
            );
            // Import is a serving boundary for UNTRUSTED external data:
            // the stored orientation flag is derived state (loop winding
            // × surface), so a file whose `same_sense` contradicts its
            // own loop winding (dishonest exporter or mapping defect)
            // must not ship that lie into downstream operators. Derive
            // the honest value and record the repair (PK-245).
            // Faces on closed surfaces are exempt: their loop bounds two
            // regions and the file's sense is the only witness of which.
            let flipped = brep.reconcile_orientation_flags_where(|b, face| {
                !matches!(
                    b.faces
                        .get(face)
                        .and_then(|f| f.surface.as_ref())
                        .map(|s| &s.geometry),
                    Some(SurfaceGeometry::Sphere { .. } | SurfaceGeometry::Torus { .. })
                )
            });
            if flipped > 0 {
                log.warn(
                    Phase::MapTopology,
                    Some(*id),
                    format!(
                        "reconciled {flipped} orientation flag(s) contradicting loop winding \
                     (file same_sense was dishonest)"
                    ),
                );
            }
        }

        // Map product structure: a shell mapped as touching pieces is one
        // general body under the general option, else a body per piece.
        if options.non_manifold == crate::step::import_general::StepNonManifold::General {
            for (id, brep) in brep_solids.iter_mut() {
                crate::step::import_general::glue_pieces(brep, *id, &mut log);
            }
        }
        let brep_solids: Vec<_> = brep_solids
            .into_iter()
            .flat_map(|(id, brep)| {
                crate::step::import_general::separate_touching_pieces(brep, id, &mut log)
                    .into_iter()
                    .map(move |b| (id, b))
            })
            .collect();
        let brep_refs: Vec<_> = brep_solids.iter().map(|(id, b)| (*id, b.clone())).collect();
        let (mut products, mut roots) = map_products(
            &graph,
            &brep_refs,
            &mut geo_cache,
            kernel_per_length,
            &mut log,
        );
        if options.non_manifold == crate::step::import_general::StepNonManifold::General {
            for shape in products.iter_mut().flat_map(|p| p.shapes.iter_mut()) {
                if let Some(merged) =
                    crate::step::import_general::merge_touching_items(&shape.solids, &mut log)
                {
                    std::sync::Arc::make_mut(shape).solids = merged;
                }
            }
        }
        // A file with solids but no product structure (some writers emit
        // bare geometry): one product holding every solid, so the
        // geometry is never silently dropped (PK-635).
        if products
            .iter()
            .all(|p| p.shapes.iter().all(|s| s.solids.is_empty()))
            && !brep_refs.is_empty()
        {
            log.warn(
                Phase::MapProduct,
                None,
                "no product carries the file's solids: importing them as one product",
            );
            products.push(crate::step::document::StepProductNode {
                name: "geometry".into(),
                id: "geometry".into(),
                children: Vec::new(),
                shapes: vec![std::sync::Arc::new(crate::step::document::ShapeRep {
                    kind: ShapeRepKind::AdvancedBrep,
                    solids: brep_refs.iter().map(|(_, b)| b.clone()).collect(),
                    context: crate::step::document::RepresentationContext::default(),
                    non_brep_items: Vec::new(),
                })],
                metadata: Default::default(),
            });
            roots = vec![products.len() - 1];
        }

        crate::step::mapping::units::convert_placements_to_kernel(
            &mut products,
            units.mm_per_length,
        );

        // Map presentation (colors, layers)
        map_presentation(&graph, &mut products, &mut log);

        // Apply product filter if specified
        if let Some(ref filter) = options.product_filter {
            for product in &mut products {
                if !filter.iter().any(|f| product.name.contains(f.as_str())) {
                    product.shapes.clear();
                }
            }
        }

        // The file's representation context survives import: its declared
        // uncertainty (in kernel units, as the document's lengths) on every
        // shape and the document, so an export of the document declares what
        // the file did (tolerant-modeling-foundations T5).
        let mut units_context = UnitContext::default();
        if let Some(u) = file_uncertainty.map(|u| u * kernel_per_length) {
            units_context.context.uncertainty = u;
            for product in &mut products {
                for shape in &mut product.shapes {
                    std::sync::Arc::make_mut(shape).context.uncertainty = u;
                }
            }
        }
        let document = StepDocument {
            products,
            roots,
            units: units_context,
            opaque_bag: OpaqueBag::default(),
        };

        // Log summary
        let error_count = log.errors().count();
        if error_count > 0 {
            log.warn(
                Phase::Validate,
                None,
                format!("import completed with {error_count} errors"),
            );
        }

        Ok(StepImportResult {
            document,
            diagnostics: log,
        })
    })
}

/// Import a STEP file from a filesystem path.
///
/// # Errors
///
/// Returns [`IoError::Io`] if the file cannot be read, or any error from
/// [`import_step`].
pub fn import_step_file(
    path: &std::path::Path,
    options: &StepImportOptions,
) -> Result<StepImportResult, IoError> {
    popkern_core::kept_report!(made {
        let data = std::fs::read(path)?;
        import_step(&data, options)
    })
}

#[cfg(test)]
#[path = "import_malformed_tests.rs"]
mod malformed_tests;

#[cfg(test)]
mod import_precision_tests {
    use super::*;
    use popkern_core::tolerance::Tolerance;
    use popkern_core::topology::BRep;

    #[test]
    fn import_deviation_tracking_expands_precision_envelope() {
        // A cylinder rim fin 2e-4 off its edge: past the 1e-4 ceiling but
        // within a 1e-3 file precision, a fact about the file the edge
        // records (its vertices holding its tube) and the envelope covers.
        let mut brep = BRep::cylinder(1.0, 2.0).unwrap();
        let (he, edge) = brep
            .half_edges
            .iter()
            .find(|(_, h)| h.origin == brep.half_edges[h.mate().unwrap_or_default()].origin)
            .map(|(he, h)| (he, h.edge))
            .unwrap();
        let pc = brep.half_edges[he].pcurve.clone().unwrap();
        brep.half_edges[he].pcurve = Some(pc.translated_uv(0.0, 2.0e-4));
        let dev = brep.edge_inconsistency(edge);
        assert!(dev > brep.max_imprecision);
        let mut log = DiagnosticLog::new();
        crate::step::import_precision::measure_import_deviations(&mut brep, 1e-3, &mut log);
        let tracked = brep.edge_tolerance(edge);
        assert!(tracked >= dev);
        assert!(brep.max_imprecision > tracked);
        assert!(brep.validate_precision_fast().is_ok());
        assert!(brep.tolerance_census().holds_contract());
        assert!(
            log.warnings()
                .any(|entry| { entry.message.contains("import precision envelope") })
        );
    }

    #[test]
    fn a_misfit_past_the_files_precision_is_rebuilt() {
        // The same fin 0.25 off: past the file's precision a stale
        // pcurve, rebuilt from the edge's curve rather than stamped.
        let mut brep = BRep::unit_cube().unwrap();
        let edge = brep.edges.keys().next().unwrap();
        let half_edge = brep.edges[edge].half_edge;
        let pc = brep.half_edges[half_edge].pcurve.clone().unwrap();
        brep.half_edges[half_edge].pcurve = Some(pc.translated_uv(0.25, 0.0));
        let mut log = DiagnosticLog::new();
        let allowance = Tolerance::default().linear();
        crate::step::import_precision::measure_import_deviations(&mut brep, allowance, &mut log);
        assert_eq!(brep.edges[edge].tolerance, None);
        assert!(brep.edge_inconsistency(edge) < 1e-9);
    }
}
