//! The records one scope collected.

use super::{CoreDecision, DecisionDetail, DecisionKind, DecisionRecord};
use crate::attempt::AttemptLog;

/// The decisions an operation made, in the order it made them.
///
/// Equality compares each record's site, kind and comparable line, so a
/// report that holds a log keeps `PartialEq`.
#[derive(Debug, Clone, Default)]
pub struct DecisionLog {
    pub(super) records: Vec<DecisionRecord>,
    pub(super) overflow: usize,
}

impl DecisionLog {
    /// Every record, in order.
    pub fn records(&self) -> &[DecisionRecord] {
        &self.records
    }

    /// Whether the log holds no record.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// How many records the log holds.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// The records of how the result was made: all but those made inside
    /// attempts that did not serve ([`DecisionRecord::discarded`]).
    pub fn standing(&self) -> impl Iterator<Item = &DecisionRecord> {
        self.records.iter().filter(|r| !r.discarded)
    }

    /// Every climb that tried more than one rung, in the order they
    /// ended.
    pub fn climbs(&self) -> impl Iterator<Item = &AttemptLog> {
        self.details::<CoreDecision>().filter_map(|d| match d {
            CoreDecision::Climbed(log) => Some(log),
            _ => None,
        })
    }

    /// The climbs of `ladder` ([`crate::attempt::Rung::LADDER`]).
    pub fn climbs_of<'a>(&'a self, ladder: &'a str) -> impl Iterator<Item = &'a AttemptLog> {
        self.climbs().filter(move |c| c.ladder == ladder)
    }

    /// Every detail of type `D`, in order.
    pub fn details<D: DecisionDetail>(&self) -> impl Iterator<Item = &D> {
        self.records.iter().filter_map(|r| r.detail_as::<D>())
    }

    /// Every record whose site is `site`, in order.
    pub fn by_site<'a>(&'a self, site: &'a str) -> impl Iterator<Item = &'a DecisionRecord> {
        self.records.iter().filter(move |r| r.site == site)
    }

    /// Every record of a fallback taken ([`DecisionKind::FellBack`]).
    pub fn fallbacks(&self) -> impl Iterator<Item = &DecisionRecord> {
        self.records
            .iter()
            .filter(|r| matches!(r.kind, DecisionKind::FellBack { .. }))
    }

    /// Emissions counted past the scope's cap and not kept.
    pub fn overflow(&self) -> usize {
        self.overflow
    }

    /// Each record's line without measurements of the run
    /// ([`DecisionDetail::comparable`]), in order: what two runs that
    /// decided alike agree on.
    pub fn comparable(&self) -> Vec<String> {
        self.records.iter().map(|r| r.detail.comparable()).collect()
    }

    /// Each record's rendered line, in order.
    pub fn rendered(&self) -> Vec<String> {
        self.records.iter().map(DecisionRecord::render).collect()
    }
}

impl PartialEq for DecisionLog {
    fn eq(&self, other: &Self) -> bool {
        self.overflow == other.overflow
            && self.records.len() == other.records.len()
            && self.records.iter().zip(&other.records).all(|(a, b)| {
                a.site == b.site
                    && a.kind == b.kind
                    && a.discarded == b.discarded
                    && a.detail.comparable() == b.detail.comparable()
            })
    }
}
