//! The branches a ring's circles meet a round surface in.
//!
//! The turn of the circles is cut into cells until, over the whole of each,
//! every root is alone in a bracket of its own: a branch then runs from
//! cell to cell by the brackets that hold it, and cannot be lost or taken
//! for another. What no cutting settles is a place where roots meet. There
//! are few of them, each is solved for as itself, and it is a turn (two
//! roots end in each other), a crossing, or a touch that no branch passes.

use super::SweepDeclined;
use super::circles::Circles;
use super::ring_boxes::Boxes;
use super::ring_cells::{Bracket, Cell, Meeting, Nearness, nearest, places_of, settle};
use super::runs::{End, EndKind, Roots, Stretch};
use crate::geometry::Point3;
use popkern_math::periodic::angle_near;
use std::f64::consts::TAU;

/// The cells first tried.
const FIRST_CELLS: usize = 16;
/// The widest run of settled cells between two unsettled ones that is no
/// run of its own.
const SLIVER: f64 = 1.0e-7;
/// How far outside a place's bracket a root still runs into it.
const AT_PLACE: f64 = 1.0e-9;

/// One root through the cells it stays alone in, with how it goes on past
/// either end.
#[derive(Debug, Clone)]
struct Branch {
    cells: Vec<((f64, f64), Bracket)>,
    ends: [Option<End>; 2],
}

/// Every branch, for the points along them.
pub(super) struct RingRoots<'a> {
    circles: &'a Circles,
    branches: Vec<Branch>,
}

impl<'a> RingRoots<'a> {
    /// The branches of `circles`, and the stretches they are run in.
    pub(super) fn new(
        circles: &'a Circles,
        near: &Nearness,
    ) -> Result<(Self, Vec<Stretch>), SweepDeclined> {
        let boxes = Boxes::new(circles);
        let mut cells = Vec::new();
        for k in 0..FIRST_CELLS {
            let at = |k: usize| TAU * k as f64 / FIRST_CELLS as f64;
            settle(&boxes, near, (at(k), at(k + 1)), &mut cells)?;
        }
        let mut all = Self {
            circles,
            branches: Vec::new(),
        };
        all.follow(cells)?;
        let whole = all.branches.iter().enumerate();
        let stretches = whole.map(|(branch, b)| match b.ends {
            [Some(from), Some(to)] => Ok(Stretch { branch, from, to }),
            _ => Err(SweepDeclined::Unsettled),
        });
        let stretches = stretches.collect::<Result<Vec<_>, _>>()?;
        Ok((all, stretches))
    }

    /// The branches through the cells, and what each ends in.
    fn follow(&mut self, mut cells: Vec<Cell>) -> Result<(), SweepDeclined> {
        let Some(rough) = cells.iter().position(|c| !c.settled()) else {
            return self.all_round(&cells);
        };
        // Begin after a place, so that each settled part is run in one go.
        for cell in &mut cells[..rough] {
            cell.turned(TAU);
        }
        cells.rotate_left(rough);
        let mut groups: Vec<(Vec<Cell>, Vec<Cell>)> = Vec::new();
        for cell in cells {
            match (cell.settled(), groups.last_mut()) {
                (true, Some((_, smooth))) => smooth.push(cell),
                (false, Some((rough, smooth))) if smooth.is_empty() => rough.push(cell),
                _ => groups.push((vec![cell], Vec::new())),
            }
        }
        absorb_slivers(&mut groups);
        // Each settled part's branches, then what meets at each place.
        let mut parts: Vec<Vec<usize>> = Vec::new();
        for (_, smooth) in &groups {
            parts.push(self.through(smooth)?);
        }
        let n = groups.len();
        let mut next_place = 0;
        for (k, (rough, _)) in groups.iter().enumerate() {
            let (before, after) = (&parts[(k + n - 1) % n], &parts[k]);
            self.meet(rough, (before, after), &mut next_place)?;
        }
        Ok(())
    }

    /// No roots meet anywhere: each branch goes round to another's start.
    fn all_round(&mut self, cells: &[Cell]) -> Result<(), SweepDeclined> {
        let found = self.through(cells)?;
        let starts: Vec<f64> = found.iter().map(|&b| self.root(0.0, b)).collect();
        for (place, &b) in found.iter().enumerate() {
            let phi = self.root(TAU, b);
            let into = nearest(phi, &starts).ok_or(SweepDeclined::Unsettled)?;
            let join = |theta: f64, root: f64, place: usize| End {
                theta,
                root,
                kind: EndKind::Join,
                place,
            };
            let ends = [join(0.0, starts[place], place), join(TAU, phi, into)];
            self.branches[b].ends = ends.map(Some);
        }
        Ok(())
    }

    /// One branch for each root of a run of settled cells.
    fn through(&mut self, cells: &[Cell]) -> Result<Vec<usize>, SweepDeclined> {
        let mut found = Vec::new();
        let Some(first) = cells.first() else {
            return Ok(found);
        };
        // Roots come and go only where they meet, never from one settled cell
        // to the next: a count that changes there lost some, which is no
        // answer (it was given as "they do not meet").
        let many = first.brackets.len();
        if cells.iter().any(|c| c.brackets.len() != many) {
            return Err(SweepDeclined::Unsettled);
        }
        for bracket in &first.brackets {
            let mut branch = Branch {
                cells: vec![(first.span, *bracket)],
                ends: [None, None],
            };
            for cell in &cells[1..] {
                let last = branch.cells.last().map(|c| c.1);
                let phi = last
                    .and_then(|b| self.circles.root_in(cell.span.0, b))
                    .ok_or(SweepDeclined::Unsettled)?;
                let next = cell.brackets.iter().find_map(|b| {
                    let near = b.holds(phi, 0.0)?;
                    let by = phi - near;
                    Some(Bracket {
                        lo: b.lo + by,
                        hi: b.hi + by,
                        alone: true,
                    })
                });
                let next = next.ok_or(SweepDeclined::Unsettled)?;
                branch.cells.push((cell.span, next));
            }
            found.push(self.branches.len());
            self.branches.push(branch);
        }
        Ok(found)
    }

    /// What becomes of the roots either side of a run of unsettled cells.
    fn meet(
        &mut self,
        rough: &[Cell],
        (before, after): (&[usize], &[usize]),
        next_place: &mut usize,
    ) -> Result<(), SweepDeclined> {
        let (Some(first), Some(last)) = (rough.first(), rough.last()) else {
            return Err(SweepDeclined::Unsettled);
        };
        let (start, stop) = (first.span.0, last.span.1);
        // Each root beside the cells: its branch, which end of it, its φ.
        let mut left: Vec<(usize, usize, f64)> = Vec::new();
        for (side, branches) in [(1, before), (0, after)] {
            for &b in branches {
                let phi = self.at_end(b, side).ok_or(SweepDeclined::Unsettled)?;
                left.push((b, side, phi));
            }
        }
        for place in places_of(rough) {
            let held = Bracket {
                lo: place.held.0,
                hi: place.held.1,
                alone: false,
            };
            let (into, on): (Vec<_>, Vec<_>) = left
                .into_iter()
                .partition(|r| held.holds(r.2, AT_PLACE).is_some());
            left = on;
            let sides = [1, 0].map(|side| into.iter().filter(|r| r.1 == side).count());
            let kind = match (place.what, sides) {
                (Meeting::Touch | Meeting::Turn, [0, 0]) => continue,
                // The turn is further on, past roots told apart again.
                (Meeting::Turn, [2, 2]) => {
                    left.extend(into);
                    continue;
                }
                (Meeting::Turn, [2, 0] | [0, 2]) => EndKind::Turn,
                (Meeting::Cross, [2, 2]) => EndKind::Cross,
                _ => return Err(SweepDeclined::Unsettled),
            };
            for (b, side, phi) in into {
                self.end(
                    b,
                    side,
                    (place.theta, angle_near(place.phi, phi)),
                    (kind, *next_place),
                );
            }
            *next_place += 1;
        }
        // The others only pass by.
        let middle = 0.5 * (start + stop);
        let (coming, going): (Vec<_>, Vec<_>) = left.into_iter().partition(|r| r.1 == 1);
        if coming.len() != going.len() {
            return Err(SweepDeclined::Unsettled);
        }
        let mut free: Vec<f64> = going.iter().map(|r| r.2).collect();
        for (b, side, phi) in coming {
            let k = nearest(phi, &free).ok_or(SweepDeclined::Unsettled)?;
            let to = std::mem::replace(&mut free[k], f64::NAN);
            let through = self
                .circles
                .root_beside(middle, 0.5 * (phi + angle_near(to, phi)));
            let kind = (EndKind::Join, *next_place);
            self.end(b, side, (middle, through), kind);
            self.end(going[k].0, 0, (middle, angle_near(through, to)), kind);
            *next_place += 1;
        }
        Ok(())
    }

    /// The root of branch `b` at the edge of its cells.
    fn at_end(&self, b: usize, side: usize) -> Option<f64> {
        let cells = &self.branches[b].cells;
        let (span, bracket) = if side == 0 {
            cells.first()?
        } else {
            cells.last()?
        };
        let theta = if side == 0 { span.0 } else { span.1 };
        self.circles.root_in(theta, *bracket)
    }

    fn end(
        &mut self,
        b: usize,
        side: usize,
        (theta, root): (f64, f64),
        (kind, place): (EndKind, usize),
    ) {
        let branch = &mut self.branches[b];
        let edge = match side {
            0 => branch.cells.first().map(|c| c.0.0),
            _ => branch.cells.last().map(|c| c.0.1),
        };
        // The same turn as the branch's own angles are in.
        let theta = angle_near(theta, edge.unwrap_or(theta));
        branch.ends[side] = Some(End {
            theta,
            root,
            kind,
            place,
        });
    }

    /// The root past the last settled cell, where it runs into `end`.
    fn running_in(&self, theta: f64, end: &End, (edge, phi): (f64, f64)) -> f64 {
        let share = ((theta - end.theta) / (edge - end.theta)).clamp(0.0, 1.0);
        let away = phi - end.root;
        let guess = end.root
            + away
                * match end.kind {
                    EndKind::Turn => share.sqrt(),
                    EndKind::Cross => share,
                    EndKind::Join | EndKind::Window | EndKind::Singular => 1.0,
                };
        let near = self.circles.root_beside(theta, guess);
        let sided = |x: &f64| match end.kind {
            EndKind::Turn | EndKind::Cross => (x - end.root) * away >= 0.0,
            EndKind::Join | EndKind::Window | EndKind::Singular => true,
        };
        if sided(&near) {
            return near;
        }
        match end.kind {
            EndKind::Cross => guess,
            EndKind::Turn | EndKind::Join | EndKind::Window | EndKind::Singular => end.root,
        }
    }
}

impl Roots for RingRoots<'_> {
    fn root(&self, theta: f64, branch: usize) -> f64 {
        let b = &self.branches[branch];
        let k = b.cells.partition_point(|c| c.0.1 < theta);
        let edge = |side: usize| Some((b.ends[side].as_ref()?, self.at_end(branch, side)?));
        let (first, last) = (b.cells[0].0.0, b.cells[b.cells.len() - 1].0.1);
        if theta < first
            && let Some((end, phi)) = edge(0)
        {
            return self.running_in(theta, end, (first, phi));
        }
        if theta > last
            && let Some((end, phi)) = edge(1)
        {
            return self.running_in(theta, end, (last, phi));
        }
        let bracket = b.cells[k.min(b.cells.len() - 1)].1;
        let found = self.circles.root_in(theta, bracket);
        found.unwrap_or_else(|| bracket.middle())
    }

    fn point(&self, theta: f64, phi: f64) -> Point3 {
        self.circles.point(theta, phi)
    }
}

/// Join the unsettled runs of cells that only a sliver parts: a turn is
/// among them, and roots about to meet move too fast there to be followed.
fn absorb_slivers(groups: &mut Vec<(Vec<Cell>, Vec<Cell>)>) {
    let wide = |cells: &[Cell]| match (cells.first(), cells.last()) {
        (Some(first), Some(last)) => last.span.1 - first.span.0,
        _ => 0.0,
    };
    let mut k = 0;
    while k + 1 < groups.len() {
        if wide(&groups[k].1) < SLIVER {
            let (rough, smooth) = groups.remove(k + 1);
            let sliver = std::mem::replace(&mut groups[k].1, smooth);
            groups[k].0.extend(sliver);
            groups[k].0.extend(rough);
        } else {
            k += 1;
        }
    }
    // Round the end: the last run before the first, a turn back.
    if groups.len() > 1 && groups.last().is_some_and(|g| wide(&g.1) < SLIVER) {
        let (rough, sliver) = groups.pop().unwrap_or_default();
        let back = rough.into_iter().chain(sliver).map(|mut cell| {
            cell.turned(-TAU);
            cell
        });
        groups[0].0.splice(0..0, back);
    }
}
