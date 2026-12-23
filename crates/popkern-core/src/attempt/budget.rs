//! The limit on tries ([`Budget`]).

use std::fmt;

/// How many attempts that build a result an operation may still make.
///
/// Passed down as a parameter, never shared between threads, and counted
/// in attempts, never in time, so every machine gives the same answer.
#[derive(Debug, Clone)]
pub struct Budget {
    limit: usize,
    spent: usize,
}

impl Budget {
    /// A budget of `limit` attempts.
    pub fn new(limit: usize) -> Self {
        Self { limit, spent: 0 }
    }

    /// Count one attempt of `ladder`.
    ///
    /// # Errors
    /// [`AttemptsExhausted`] when the limit was already spent.
    pub fn spend(&mut self, ladder: &'static str) -> Result<(), AttemptsExhausted> {
        if self.spent >= self.limit {
            return Err(AttemptsExhausted {
                ladder,
                limit: self.limit,
            });
        }
        self.spent += 1;
        Ok(())
    }

    /// Attempts counted so far.
    pub fn spent(&self) -> usize {
        self.spent
    }
}

/// An operation stopped after its limit of attempts. It is an answer: no
/// other rung is tried after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AttemptsExhausted {
    /// The ladder being climbed.
    pub ladder: &'static str,
    /// The limit reached.
    pub limit: usize,
}

impl fmt::Display for AttemptsExhausted {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "gave up after {} attempts ({})", self.limit, self.ladder)
    }
}

impl std::error::Error for AttemptsExhausted {}
