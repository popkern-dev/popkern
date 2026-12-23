//! How well a fillet pass served the corners it was run again for.

use std::collections::BTreeSet;

use popkern_core::topology::VertexHandle;

use crate::types::BlendResult;

/// Keep-better ranking for a served candidate over the retried corner
/// set: crossing-freedom first (the hard serving-validity floor),
/// commercial cap-outer bars second, then measured quality. Ordered
/// so `>=` means "at least as good".
#[derive(Clone, Copy)]
pub(super) struct ServeScore {
    pub meets_bars: bool,
    pub crossing_free: bool,
    pub worst_g0: f64,
    pub worst_g1: f64,
}

impl ServeScore {
    const MAX_CAP_OUTER_G0: f64 = 5.0e-3;
    const MAX_CAP_OUTER_G1: f64 = 5.0e-2;
}

impl PartialEq for ServeScore {
    fn eq(&self, other: &Self) -> bool {
        self.partial_cmp(other) == Some(std::cmp::Ordering::Equal)
    }
}

impl PartialOrd for ServeScore {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        (
            self.crossing_free,
            self.meets_bars,
            std::cmp::Reverse(ordered_float(self.worst_g1)),
            std::cmp::Reverse(ordered_float(self.worst_g0)),
        )
            .partial_cmp(&(
                other.crossing_free,
                other.meets_bars,
                std::cmp::Reverse(ordered_float(other.worst_g1)),
                std::cmp::Reverse(ordered_float(other.worst_g0)),
            ))
    }
}

fn ordered_float(value: f64) -> u64 {
    // Non-negative continuity measures order correctly through their
    // IEEE bit patterns; NaN (unmeasured) ranks worst of all.
    if value.is_nan() {
        u64::MAX
    } else {
        value.to_bits()
    }
}

/// Measure a candidate's serve over the retried corner set: worst
/// served cap-outer continuity across the corners' recorded cap faces
/// (direct AND vertex-blend routes record them), plus crossing state. A
/// corner with no measurable seam contributes NaN, which fails the
/// bars and ranks worst — quality claims need evidence.
pub(super) fn serve_score(
    result: &BlendResult,
    corners: &BTreeSet<VertexHandle>,
    has_crossings: bool,
) -> ServeScore {
    let mut worst_g0 = 0.0f64;
    let mut worst_g1 = 0.0f64;
    for route in result
        .repair_report
        .apex_routes
        .iter()
        .filter(|route| corners.contains(&route.vertex))
    {
        match crate::construct::cap_outer_acceptance::worst_cap_support_continuity(
            &result.brep,
            &route.built_faces,
        ) {
            Some((g0, g1)) => {
                worst_g0 = worst_g0.max(g0);
                worst_g1 = worst_g1.max(g1);
            }
            None => {
                worst_g0 = f64::NAN;
                worst_g1 = f64::NAN;
                break;
            }
        }
    }
    ServeScore {
        meets_bars: worst_g0 <= ServeScore::MAX_CAP_OUTER_G0
            && worst_g1 <= ServeScore::MAX_CAP_OUTER_G1,
        crossing_free: !has_crossings,
        worst_g0,
        worst_g1,
    }
}

#[cfg(test)]
mod tests {
    use super::ServeScore;

    fn score(crossing_free: bool, worst_g0: f64, worst_g1: f64) -> ServeScore {
        ServeScore {
            meets_bars: worst_g0 <= ServeScore::MAX_CAP_OUTER_G0
                && worst_g1 <= ServeScore::MAX_CAP_OUTER_G1,
            crossing_free,
            worst_g0,
            worst_g1,
        }
    }

    /// PK-258 keep-better ranking: crossing-freedom is the hard
    /// serving-validity floor, commercial bars second, measured
    /// quality third, and unmeasured (NaN) ranks worst of all.
    #[test]
    fn keep_better_ranking_orders_validity_then_bars_then_quality() {
        // A crossing-free serve beats a crossing-flagged one no matter
        // the quality gap (the flagged body cannot pass the serving
        // gate) — the 0.755 vertex-blend fan vs 1e-4 flagged direct case.
        assert!(score(true, 1.0e-2, 0.755) > score(false, 1.0e-8, 1.0e-4));
        // Between validity-equal candidates the commercial bars, then
        // the measured quality, decide — the quality-blind adoption
        // this contract replaces.
        assert!(score(true, 1.0e-6, 1.0e-4) > score(true, 1.0e-2, 0.755));
        assert!(score(false, 1.0e-6, 1.0e-4) > score(false, 1.0e-6, 2.0e-4));
        // Unmeasured quality (no served corner faces) ranks worst
        // among validity-equal candidates: quality claims need
        // evidence.
        assert!(score(true, 1.0e-2, 0.755) > score(true, f64::NAN, f64::NAN));
        // Ties adopt the retry via `>=`.
        assert!(score(true, 1.0e-6, 1.0e-4) >= score(true, 1.0e-6, 1.0e-4));
    }
}
