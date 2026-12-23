//! One climb of a ladder ([`Climb`]).

use std::borrow::Cow;
use std::sync::Arc;

use super::forced::is_forced;
use super::{
    Attempt, AttemptEvidence, AttemptLog, AttemptOutcome, AttemptsExhausted, Evidence, Rung,
};
use crate::decision::{self, CoreDecision, DecisionDetail, Mark, Span};

/// One climb of a ladder: hands out its rungs in order and keeps how each
/// attempt ended. The record is written when the climb ends (a rung
/// served or answered, no rung is left, or the climb is dropped).
#[derive(Debug)]
pub struct Climb<R: Rung> {
    order: Cow<'static, [R]>,
    at: usize,
    attempts: Vec<Attempt>,
    /// The attempt being made, and where the decision log stood.
    open: Option<(R, Mark)>,
    /// Attempts that built a result still in the running: their index in
    /// `attempts` and the records they made.
    held: Vec<(R, usize, Span)>,
    recorded: bool,
}

impl<R: Rung> Climb<R> {
    /// A climb of the rungs of `order`, first to last.
    pub fn new(order: &'static [R]) -> Self {
        Self::over(Cow::Borrowed(order))
    }

    /// A climb of an order made for this request.
    pub fn of(order: Vec<R>) -> Self {
        Self::over(Cow::Owned(order))
    }

    fn over(order: Cow<'static, [R]>) -> Self {
        Self {
            order,
            at: 0,
            attempts: Vec::new(),
            open: None,
            held: Vec::new(),
            recorded: false,
        }
    }

    /// The next rung to try, or `None` when the ladder is spent. The
    /// attempt before it must have been closed.
    pub fn next_rung(&mut self) -> Option<R> {
        self.abandon();
        if self.recorded {
            return None;
        }
        loop {
            let Some(rung) = self.order.get(self.at).copied() else {
                if self.held.is_empty() {
                    self.record();
                }
                return None;
            };
            self.at += 1;
            if is_forced(rung) {
                self.attempts.push(Attempt {
                    rung: rung.name(),
                    outcome: AttemptOutcome::Declined(Evidence::Forced),
                });
                continue;
            }
            self.open = Some((rung, decision::mark()));
            return Some(rung);
        }
    }

    /// Whether `rung` is the one [`Self::next_rung`] hands out next.
    pub fn next_is(&self, rung: R) -> bool
    where
        R: PartialEq,
    {
        !self.recorded
            && self.order[self.at.min(self.order.len())..]
                .iter()
                .find(|r| !is_forced(**r))
                == Some(&rung)
    }

    /// The attempt served: the climb is over.
    pub fn served(&mut self) {
        if self.close(AttemptOutcome::Served).is_some() {
            self.record();
        }
    }

    /// The attempt settled the question with an error: the climb is over.
    pub fn answered(&mut self, evidence: impl AttemptEvidence) {
        let evidence = Evidence::Reason(Arc::new(evidence));
        if self.close(AttemptOutcome::Answered(evidence)).is_some() {
            self.record();
        }
    }

    /// The attempt could not serve; the next rung may.
    pub fn declined(&mut self, evidence: impl AttemptEvidence) {
        let evidence = Evidence::Reason(Arc::new(evidence));
        if let Some((_, _, span)) = self.close(AttemptOutcome::Declined(evidence)) {
            decision::discard(&span);
        }
    }

    /// As [`Self::declined`], the decline a catalogued decision, which is
    /// emitted here: its line and the climb's record are one value.
    pub fn fell_back(&mut self, decision: impl DecisionDetail) {
        let detail: Arc<dyn DecisionDetail> = Arc::new(decision);
        let evidence = Evidence::Decision(Arc::clone(&detail));
        if let Some((_, _, span)) = self.close(AttemptOutcome::Declined(evidence)) {
            decision::discard(&span);
        }
        decision::emit_of_climb(detail, R::LADDER);
    }

    /// Emit a catalogued line of this ladder (a decision its record alone
    /// does not carry), without closing the attempt.
    pub fn line(&self, decision: impl DecisionDetail) {
        decision::emit_of_climb(Arc::new(decision), R::LADDER);
    }

    /// The rung is in the list and does not apply here.
    pub fn skipped(&mut self, why: &'static str) {
        self.close(AttemptOutcome::Skipped(why));
    }

    /// The attempt built a result; whether it serves is decided once the
    /// others are built ([`Self::choose`]).
    pub fn held(&mut self) {
        if let Some((rung, index, span)) = self.close(AttemptOutcome::Beaten) {
            self.held.push((rung, index, span));
        }
    }

    /// Of the attempts [`Self::held`], `rung`'s serves (its last, when it
    /// was tried more than once) and the others are beaten.
    pub fn choose(&mut self, rung: R) {
        let chosen = self.held.iter().rposition(|(r, _, _)| *r == rung);
        for (i, (_, index, span)) in std::mem::take(&mut self.held).into_iter().enumerate() {
            if Some(i) == chosen {
                self.attempts[index].outcome = AttemptOutcome::Served;
            } else {
                decision::discard(&span);
            }
        }
        self.record();
    }

    /// Close the attempt by `result`: served, or answered with its error.
    /// For a last rung, whose result is the ladder's either way. The
    /// caller holds the typed error; the record keeps its message.
    pub fn settle<T, E: std::fmt::Display>(&mut self, result: Result<T, E>) -> Result<T, E> {
        match &result {
            Ok(_) => self.served(),
            Err(e) => self.answered(e.to_string()),
        }
        result
    }

    /// What a ladder with no rung left and no error in hand returns:
    /// every rung was skipped, or a test forced it to decline.
    pub fn exhausted(&self) -> AttemptsExhausted {
        AttemptsExhausted {
            ladder: R::LADDER,
            limit: self.at,
        }
    }

    /// The attempts closed so far, in order.
    pub fn attempts(&self) -> &[Attempt] {
        &self.attempts
    }

    fn close(&mut self, outcome: AttemptOutcome) -> Option<(R, usize, Span)> {
        let (rung, mark) = self.open.take()?;
        self.attempts.push(Attempt {
            rung: rung.name(),
            outcome,
        });
        Some((rung, self.attempts.len() - 1, mark.to_here()))
    }

    /// Close an attempt nobody closed. An early return past an open
    /// climb leaves it, so debug builds panic there; an unwinding one is
    /// the panic's own doing.
    fn abandon(&mut self) {
        if self.open.is_none() {
            return;
        }
        if let Some((rung, _, span)) = self.close(AttemptOutcome::Abandoned) {
            decision::discard(&span);
            debug_assert!(
                std::thread::panicking(),
                "{}: the attempt of {} was left without an outcome",
                R::LADDER,
                rung.name()
            );
        }
    }

    fn record(&mut self) {
        if std::mem::replace(&mut self.recorded, true) {
            return;
        }
        // Results held and never chosen are beaten too.
        for (_, _, span) in std::mem::take(&mut self.held) {
            decision::discard(&span);
        }
        let log = AttemptLog {
            ladder: R::LADDER,
            owner: R::OWNER,
            equal: R::EQUAL,
            attempts: std::mem::take(&mut self.attempts),
        };
        if log.worth_recording() {
            decision::emit(CoreDecision::Climbed(log));
        }
    }
}

impl<R: Rung> Drop for Climb<R> {
    fn drop(&mut self) {
        // Before the panic a debug build may raise, so the record is kept.
        self.abandon();
        self.record();
    }
}
