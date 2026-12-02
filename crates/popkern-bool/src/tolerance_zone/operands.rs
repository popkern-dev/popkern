//! The bodies a vertex table resolves over, and the two each record
//! lies between (W4, one identity authority over N bodies).
//!
//! A two-operand boolean's records all lie between operands 0 and 1:
//! a record's `face_a` is on operand 0 and its `face_b` on operand 1.
//! The partition's table holds the records of every overlapping pair of
//! its bodies, so record `k`'s faces are on the bodies `pairs[k]` names.
//! Every reading of a record's faces as operands goes through
//! [`Operands::record_faces`], so one table serves both.

use popkern_core::topology::{BRep, FaceHandle};

use crate::intersect::IntersectionRecord;

/// The bodies of a vertex table and the body pair of each record.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Operands<'a> {
    bodies: Bodies<'a>,
    /// Each record's bodies; `None`: every record lies between bodies
    /// 0 and 1 (a two-operand boolean).
    pairs: Option<&'a [[usize; 2]]>,
}

/// A two-operand boolean's pair, held by value, or the partition's
/// bodies.
#[derive(Debug, Clone, Copy)]
enum Bodies<'a> {
    Two([&'a BRep; 2]),
    Many(&'a [&'a BRep]),
}

impl<'a> Bodies<'a> {
    fn slice(&self) -> &[&'a BRep] {
        match self {
            Bodies::Two(two) => two,
            Bodies::Many(many) => many,
        }
    }
}

impl<'a> Operands<'a> {
    /// A two-operand boolean's: `bodies` are A and B, every record
    /// between them.
    pub(crate) fn two(bodies: [&'a BRep; 2]) -> Self {
        Self {
            bodies: Bodies::Two(bodies),
            pairs: None,
        }
    }

    /// The partition's: record `k` lies between the bodies `pairs[k]`.
    pub(crate) fn over(bodies: &'a [&'a BRep], pairs: &'a [[usize; 2]]) -> Self {
        Self {
            bodies: Bodies::Many(bodies),
            pairs: Some(pairs),
        }
    }

    /// Body `k`.
    pub(crate) fn body(&self, k: usize) -> &'a BRep {
        self.bodies.slice()[k]
    }

    /// The bodies, in order.
    pub(crate) fn iter(&self) -> impl Iterator<Item = &'a BRep> + '_ {
        self.bodies.slice().iter().copied()
    }

    /// The bodies record `record` lies between: its `face_a`'s, then
    /// its `face_b`'s.
    pub(crate) fn pair(&self, record: usize) -> [usize; 2] {
        self.pairs
            .and_then(|p| p.get(record).copied())
            .unwrap_or([0, 1])
    }

    /// Record `record`'s two faces with their bodies.
    pub(crate) fn record_faces(
        &self,
        record: usize,
        r: &IntersectionRecord,
    ) -> [(usize, FaceHandle); 2] {
        let [i, j] = self.pair(record);
        [(i, r.face_a), (j, r.face_b)]
    }
}

impl std::ops::Index<usize> for Operands<'_> {
    type Output = BRep;

    fn index(&self, k: usize) -> &BRep {
        self.body(k)
    }
}
