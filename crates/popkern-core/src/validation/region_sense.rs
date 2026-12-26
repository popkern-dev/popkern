//! Region sense (unified topology §5.9): a solid region's faces point
//! out of its material.
//!
//! A face's back side lies in the solid region's shell, so its folded
//! normal (`flag ? n : -n`) must point away from the material: the
//! outer shell then encloses positive folded-normal volume and every
//! cavity shell negative. The volume is the sampled wedge integral of
//! [`BRep::enclosed_folded_volume`]; a shell too thin or open to call is
//! not judged, nor one that reads wrong by less than its samples' doubt.
//! Faces with both sides in the shell (a sheet inside the solid) bound no
//! volume and are left out. A cavity shell also lies inside its region's
//! outer shell: a ring's outside, taken for a cavity of the cone whose tip
//! touched it, had a cavity's sense and lay round the cone (corpus CT-E
//! 5852).

use crate::answer::{Answer, UndecidedReason};
use crate::error::ValidationError;
use crate::topology::{BRep, FaceHandle};

impl BRep {
    /// Every solid region shell whose folded normals point into the
    /// material ([`ValidationError::RegionSense`]).
    pub fn validate_region_sense_all(&self) -> Vec<ValidationError> {
        self.region_sense_findings(&mut Vec::new())
    }

    /// [`Self::validate_region_sense_all`], pushing to `unmeasured` each
    /// shell whose enclosed volume it cannot measure.
    pub(crate) fn region_sense_findings(
        &self,
        unmeasured: &mut Vec<crate::validation::report::EntityRef>,
    ) -> Vec<ValidationError> {
        let mut errors = Vec::new();
        for region in self.solid_regions() {
            let outer_shell = self.region_outer_shell(region);
            let around = outer_shell.map_or_else(Vec::new, |s| self.shell_sides(s));
            for shell in self.region_shells(region) {
                let sides = self.shell_sides(shell);
                let outer = Some(shell) == outer_shell;
                if !outer && !sides.is_empty() {
                    match self.lies_within(&sides, &around) {
                        Answer::Known(true) => {}
                        Answer::Known(false) => {
                            errors.push(ValidationError::CavityOutside { region, shell });
                            continue;
                        }
                        Answer::Undecided(_) => {
                            unmeasured.push(crate::validation::report::EntityRef::Shell(shell));
                        }
                    }
                }
                let faces: Vec<FaceHandle> =
                    sides.iter().filter(|s| s.1 > 0.0).map(|s| s.0).collect();
                if faces.is_empty() {
                    continue;
                }
                let Some((volume, doubt)) = self.enclosed_folded_reading(&faces) else {
                    unmeasured.push(crate::validation::report::EntityRef::Shell(shell));
                    continue;
                };
                if (volume > 0.0) != outer && volume.abs() <= doubt {
                    unmeasured.push(crate::validation::report::EntityRef::Shell(shell));
                } else if (volume > 0.0) != outer {
                    errors.push(ValidationError::RegionSense {
                        region,
                        shell,
                        outer,
                        volume,
                    });
                }
            }
        }
        errors
    }

    /// Whether the shell of `sides` lies inside the closed set `around`,
    /// read at the first point of it clear of that set: shells of one
    /// region touch and never cross. A set turned inside out holds what it
    /// goes round all the same; its sense is another finding.
    fn lies_within(
        &self,
        sides: &[(FaceHandle, f64)],
        around: &[(FaceHandle, f64)],
    ) -> Answer<bool> {
        let mut told = Answer::Undecided(UndecidedReason::WindingUnsettled { winding: None });
        for q in sides.iter().filter_map(|s| self.face_interior_sample(s.0)) {
            told = told.or_ask(|_| self.winding_about(around, q).map(|w| w != 0));
        }
        told
    }
}

#[cfg(test)]
#[path = "region_sense_tests.rs"]
mod tests;
