//! Marking the records an attempt made when it did not serve
//! ([`crate::decision::DecisionRecord::discarded`]).

use super::{SCOPE_CAP, STACK, Scope};

/// Where a thread's innermost scope stood when an attempt began.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Mark {
    /// The scope and the place its next record takes; `None` with no
    /// scope open.
    at: Option<(usize, u64)>,
}

/// The records one attempt made: a range of places in the scope it began
/// in.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Span {
    range: Option<(usize, u64, u64)>,
}

/// Mark where this thread's innermost scope stands.
pub(crate) fn mark() -> Mark {
    let at = STACK
        .try_with(|s| {
            let stack = s.try_borrow().ok()?;
            Some((stack.len().checked_sub(1)?, stack.last()?.next))
        })
        .ok()
        .flatten();
    Mark { at }
}

impl Mark {
    /// What the scope received since the mark.
    pub(crate) fn to_here(self) -> Span {
        let range = self.at.and_then(|(depth, from)| {
            STACK
                .try_with(|s| {
                    let stack = s.try_borrow().ok()?;
                    Some((depth, from, stack.get(depth)?.next))
                })
                .ok()
                .flatten()
        });
        Span { range }
    }
}

/// Mark every record of `span` discarded. The mark stays when the scope
/// passes its records up and through a [`super::capture`] hand-off.
pub(crate) fn discard(span: &Span) {
    let Some((depth, from, to)) = span.range else {
        return;
    };
    if from == to {
        return;
    }
    let _ = STACK.try_with(|s| {
        if let Ok(mut stack) = s.try_borrow_mut()
            && let Some(scope) = stack.get_mut(depth)
        {
            scope.discard(from, to);
        }
    });
}

impl Scope {
    fn discard(&mut self, from: u64, to: u64) {
        let start = self.places.partition_point(|&p| p < from);
        let end = self.places.partition_point(|&p| p < to);
        for r in &mut self.log.records[start..end] {
            if !std::mem::replace(&mut r.discarded, true) {
                self.discarded += 1;
            }
        }
    }

    /// Make room in a full scope: the records of attempts that did not
    /// serve go first, counted as overflow. Only when they are a fair
    /// share of it, so a scope that stays full is not swept per record.
    pub(super) fn evict_discarded(&mut self) {
        if self.discarded < SCOPE_CAP / 8 {
            return;
        }
        let site = self.log.records.iter().find(|r| r.discarded);
        if let Some(r) = site {
            self.overflow_site.get_or_insert(r.site);
        }
        let mut keep = self.log.records.iter().map(|r| !r.discarded);
        self.places.retain(|_| keep.next().unwrap_or(true));
        self.log.records.retain(|r| !r.discarded);
        self.log.overflow += std::mem::take(&mut self.discarded);
    }
}
