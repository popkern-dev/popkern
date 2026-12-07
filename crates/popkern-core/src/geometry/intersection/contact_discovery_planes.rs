//! Plane pairs the contact search need not visit (PK-1329).

use super::ParamWindow;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Whether `s1` and `s2` are planes whose signed gap, linear over `s1`
/// with gradient `|n₁ × n₂|`, changes by more than `linear` across `w1`:
/// it has no critical point there, so they have no contact, near miss or
/// deep extremum to find. Nearer parallel the full search decides (a
/// gap constant within the tolerance is a coincidence or a near miss).
/// Searching such pairs anyway made a cut beside many planar walls cost
/// with their number (a slotted disc's late slot, PK-1329).
pub(crate) fn planes_meet_at_an_angle(
    s1: &SurfaceGeometry,
    w1: ParamWindow,
    s2: &SurfaceGeometry,
    linear: f64,
) -> bool {
    let (SurfaceGeometry::Plane { normal: n1, .. }, SurfaceGeometry::Plane { normal: n2, .. }) =
        (s1, s2)
    else {
        return false;
    };
    let ((u0, u1), (v0, v1)) = w1;
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) {
        return false;
    }
    // The window's narrower side in space: the least run the gap's
    // gradient may cross within it.
    let width = s1
        .point_at(u0, v0)
        .distance_to(&s1.point_at(u1, v0))
        .min(s1.point_at(u0, v0).distance_to(&s1.point_at(u0, v1)));
    n1.cross(n2).length() * width > linear
}

#[cfg(test)]
#[path = "contact_discovery_planes_tests.rs"]
mod tests;
