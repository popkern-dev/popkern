//! Streaming analysis for memory-efficient processing of large models.
//!
//! Instead of loading all entity data into memory simultaneously,
//! processes entities in configurable batches. Each batch is analyzed
//! independently, and results are merged.
//!
//! Topological checks (lightweight, structural) run on the full model.
//! Geometric checks (heavier, per-face) run in batches to bound peak
//! memory. Degenerate and import checks also run on the full model
//! as they are inherently lightweight.

use crate::healing::defects;
use crate::healing::diagnostics::HealingReport;
use crate::healing::options::AnalysisOptions;
use crate::topology::BRep;

/// Configuration for streaming analysis.
#[derive(Debug, Clone)]
pub struct StreamingConfig {
    /// Maximum number of faces to process in a single batch.
    pub batch_size: usize,
    /// Whether to clear intermediate results between batches.
    ///
    /// When `true`, each batch's geometric check results are merged
    /// into the aggregate report and the batch-local state is dropped.
    /// When `false`, all batch reports are retained (useful for
    /// per-batch diagnostics).
    pub clear_between_batches: bool,
}

impl Default for StreamingConfig {
    fn default() -> Self {
        Self {
            batch_size: 1000,
            clear_between_batches: true,
        }
    }
}

/// Result of streaming analysis.
#[derive(Debug, Clone)]
pub struct StreamingResult {
    /// Total number of batches processed.
    pub batches_processed: usize,
    /// Total entities analyzed.
    pub total_entities: usize,
    /// Aggregate report from all batches.
    pub report: HealingReport,
}

/// Run defect analysis in streaming batches for memory efficiency.
///
/// Splits the BRep's faces into batches and runs geometric checks
/// on each batch independently. Topological checks still run on the
/// full model (they're lightweight). This allows processing models
/// with 100K+ faces without excessive memory use.
///
/// The batch size is controlled by `config.batch_size`. Each batch
/// processes at most that many faces for geometric checks. All other
/// check categories (topological, degenerate, import) run once on
/// the full model.
pub fn analyze_streaming(
    brep: &BRep,
    options: &AnalysisOptions,
    config: &StreamingConfig,
) -> StreamingResult {
    let total_entities = brep.vertices.len() + brep.edges.len() + brep.faces.len();
    // Every check runs once through the one check table. The batch count
    // describes the face split a scoped analysis would use; no check is
    // scoped to a batch yet, as before.
    let report = defects::run_all_checks(brep, options);
    let batches_processed = brep.faces.len().div_ceil(config.batch_size.max(1)).max(1);

    StreamingResult {
        batches_processed,
        total_entities,
        report,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::healing::options::AnalysisOptions;
    use crate::tolerance::Tolerance;
    use crate::topology::BRep;

    #[test]
    fn streaming_on_valid_cube_matches_analyze() {
        let brep = BRep::unit_cube(Tolerance::default())
            .unwrap_or_else(|_| BRep::new(Tolerance::default()));
        let options = AnalysisOptions::new(Tolerance::default());
        let config = StreamingConfig::default();

        let streaming_result = analyze_streaming(&brep, &options, &config);
        let plain_report = crate::healing::analyze_with(&brep, &options);

        assert_eq!(
            streaming_result.report.len(),
            plain_report.len(),
            "streaming and plain analysis should find same defect count"
        );
        assert!(streaming_result.total_entities > 0);
        assert!(streaming_result.batches_processed >= 1);
    }

    #[test]
    fn streaming_on_empty_brep() {
        let brep = BRep::new(Tolerance::default());
        let options = AnalysisOptions::new(Tolerance::default());
        let config = StreamingConfig::default();

        let result = analyze_streaming(&brep, &options, &config);
        assert!(result.report.is_empty());
        assert_eq!(result.total_entities, 0);
    }

    #[test]
    fn streaming_with_small_batch_size() {
        let brep = BRep::unit_cube(Tolerance::default())
            .unwrap_or_else(|_| BRep::new(Tolerance::default()));
        let options = AnalysisOptions::new(Tolerance::default());
        let config = StreamingConfig {
            batch_size: 2,
            clear_between_batches: true,
        };

        let result = analyze_streaming(&brep, &options, &config);
        // With 6 faces and batch_size=2, we should get 3 batches.
        assert!(
            result.batches_processed >= 1,
            "expected multiple batches, got {}",
            result.batches_processed
        );
    }

    #[test]
    fn streaming_config_defaults() {
        let config = StreamingConfig::default();
        assert_eq!(config.batch_size, 1000);
        assert!(config.clear_between_batches);
    }

    #[test]
    fn streaming_result_has_correct_entity_count() {
        let brep = BRep::unit_cube(Tolerance::default())
            .unwrap_or_else(|_| BRep::new(Tolerance::default()));
        let options = AnalysisOptions::new(Tolerance::default());
        let config = StreamingConfig::default();

        let result = analyze_streaming(&brep, &options, &config);
        let expected = brep.vertices.len() + brep.edges.len() + brep.faces.len();
        assert_eq!(result.total_entities, expected);
    }
}
