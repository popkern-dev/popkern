//! Inner-loop winding: a face's holes wind against its outer loop.
//!
//! Every loop keeps the face's material on its left (walking the
//! half-edges with the flag-folded normal up), so with the flag `true`
//! the outer loop runs counter-clockwise in UV and each inner loop
//! clockwise. The winding-honesty audit measures the outer loop only.
//! An inner loop wound like the outer one still twins with its
//! neighbours, so the shell closes and every structural check passes,
//! but the material lies on opposite sides of that loop (measured: a
//! mixed-sense scoped union served half inside out through a boss
//! bottom's hole, signed volume -606.7 for +617.9; PK-916, PK-923).
//!
//! The check measures each inner loop with the audit's own shoelace
//! (`loop_signed_uv_area`): loops that wrap a period or touch a pole
//! have no UV winding there and are skipped, as are loops under the
//! audit's perimeter-relative degeneracy floor.

use crate::error::ValidationError;
use crate::geometry::SurfaceGeometry;
use crate::topology::{BRep, FaceHandle, LoopHandle};

impl BRep {
    /// Whether `face`'s flag agrees with its holes, whose winding is
    /// measured where the outer loop's is not (through a pole): `None`
    /// with no measurable hole, or where two disagree. A neighbour's
    /// normal decided such a face before, across an edge near tangent, and
    /// a ball cut twice by a torus was served inside out with its hole
    /// wound like its outer loop (generated corpus TB-V 16376, PK-1397).
    pub(super) fn hole_witness(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        orientation: bool,
    ) -> Option<bool> {
        let mut verdict = None;
        for &l in &self.faces.get(face)?.inner_loops {
            let Some(clockwise) = self.measured_clockwise(l, surface) else {
                continue;
            };
            let honest = clockwise == orientation;
            if verdict.is_some_and(|v| v != honest) {
                return None;
            }
            verdict = Some(honest);
        }
        verdict
    }

    /// Whether `l` runs clockwise in `surface`'s chart; `None` where it has
    /// no winding there or is under the audit's degeneracy floor.
    fn measured_clockwise(&self, l: LoopHandle, surface: &SurfaceGeometry) -> Option<bool> {
        let area = self.loop_signed_uv_area(l, surface).ok()?;
        (area.signed.abs() > area.perimeter.powi(2) * 1.0e-12).then_some(area.signed < 0.0)
    }

    /// One [`ValidationError::InnerLoopWinding`] per determinate inner
    /// loop that winds the same way as its face's flag says the outer
    /// loop does.
    pub fn validate_inner_loop_winding_all(&self) -> Vec<ValidationError> {
        self.inner_loop_winding_findings(&mut Vec::new())
    }

    /// [`Self::validate_inner_loop_winding_all`], pushing to `unmeasured`
    /// each hole it cannot read (wrapping a period or touching a pole, or
    /// under the degeneracy floor).
    pub(crate) fn inner_loop_winding_findings(
        &self,
        unmeasured: &mut Vec<crate::validation::report::EntityRef>,
    ) -> Vec<ValidationError> {
        use crate::validation::report::EntityRef;
        let mut errors = Vec::new();
        for (face, fd) in &self.faces {
            let Some(sof) = fd.surface.as_ref() else {
                continue;
            };
            for &l in &fd.inner_loops {
                let Ok(area) = self.loop_signed_uv_area(l, &sof.geometry) else {
                    unmeasured.push(EntityRef::Loop(l));
                    continue;
                };
                if area.signed.abs() <= area.perimeter.powi(2) * 1.0e-12 {
                    unmeasured.push(EntityRef::Loop(l));
                    continue;
                }
                if (area.signed > 0.0) == sof.orientation {
                    errors.push(ValidationError::InnerLoopWinding {
                        face,
                        loop_: l,
                        signed_uv_area: area.signed,
                        orientation: sof.orientation,
                    });
                }
            }
        }
        errors
    }
}
