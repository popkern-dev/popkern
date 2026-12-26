//! A solid's shell whose faces no longer hang together is several shells.
//!
//! Splitting a face at a pinch ([`BRep::split_faces_at_pinches`]) can take
//! away all that joined the pieces either side of the vertex: a prism over
//! a bow tie becomes two prisms touching at two points. Left on one shell
//! they were an invalid body, which the general policy took for a glued
//! one and served (corpus YF-V 1078). Each piece of an outer shell
//! enclosing positive volume is a solid of its own; a piece enclosing
//! negative volume bounds a cavity of the solid, as every piece of an
//! inner shell does.

use crate::topology::{BRep, FaceHandle, Region, RegionHandle, RegionKind, ShellHandle};

impl BRep {
    /// Give each piece of a solid's shell a shell of its own, and its
    /// region (module doc). Returns the shells made. A shell whose pieces
    /// do not read, or whose cavities have several solids to lie in, is
    /// left whole for the validator to report.
    pub(super) fn part_disconnected_shells(&mut self) -> usize {
        let solid: Vec<(ShellHandle, RegionHandle)> = self
            .shells
            .iter()
            .filter(|(_, s)| self.region_kind(s.region) == Some(RegionKind::Solid))
            .map(|(h, s)| (h, s.region))
            .collect();
        let mut made = 0;
        for (shell, region) in solid {
            if self.shell_pieces(shell).len() < 2 {
                continue;
            }
            let mut work = self.clone();
            if let Some(parted) = work.part_shell(shell, region) {
                *self = work;
                made += parted;
            }
        }
        made
    }

    /// Part `shell` of the solid `region`; `None`, the body half changed,
    /// where its pieces cannot be placed.
    fn part_shell(&mut self, shell: ShellHandle, region: RegionHandle) -> Option<usize> {
        let outer = self.region_outer_shell(region) == Some(shell);
        let front = self.front_of(shell)?;
        let mut backs = vec![shell];
        backs.extend(self.separate_shell_pieces(shell));
        self.separate_shell_pieces(front);
        let mut solids = Vec::new();
        let mut cavities = Vec::new();
        for &back in &backs {
            let faces = self.faces.iter().filter(|(_, f)| f.back == back);
            let sides: Vec<(FaceHandle, f64)> = faces.map(|(h, _)| (h, 1.0)).collect();
            match self.enclosed_signed_volume(&sides)? {
                v if v > 0.0 => solids.push(back),
                _ => cavities.push(back),
            }
        }
        let placed = match outer {
            true => solids.len() == 1 || (!solids.is_empty() && cavities.is_empty()),
            false => solids.is_empty(),
        };
        if !placed {
            return None;
        }
        if let Some((&first, rest)) = solids.split_first() {
            self.regions.at(region).shell = first;
            for &back in rest {
                let kind = RegionKind::Solid;
                let own = self.regions.insert(Region { kind, shell: back });
                self.shells.at(back).region = own;
            }
        }
        for &back in &cavities {
            let across = self.front_of(back)?;
            // An inner shell's void stays bounded by the piece that kept
            // its shell.
            if !outer && across == front {
                continue;
            }
            let own = self.regions.insert(Region {
                kind: RegionKind::Void,
                shell: across,
            });
            self.shells.at(across).region = own;
        }
        Some(backs.len() - 1)
    }

    /// The one shell in a void across every face backed by `shell`.
    fn front_of(&self, shell: ShellHandle) -> Option<ShellHandle> {
        let mut fronts = self.faces.values().filter(|f| f.back == shell);
        let front = fronts.next()?.front;
        let void = self.shell_region(front).and_then(|r| self.region_kind(r));
        (void == Some(RegionKind::Void) && front != shell && fronts.all(|f| f.front == front))
            .then_some(front)
    }
}

#[cfg(test)]
#[path = "pinch_shell_split_tests.rs"]
mod tests;
