//! Which grid stations of one surface can stand near a contact with the
//! other: a contact lies in the other patch's box, so a station farther from
//! it than two grid steps is no contact's nearest, and its foot is not sought
//! (a box's whole face against a small corner patch took 0.2 s of closest
//! points for each pair, PK-1402).

use super::{NEAR_MISS_FACTOR, ParamWindow};
use crate::geometry::Point3;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Grid steps from the box within which a station is searched.
const STEPS: f64 = 2.0;

/// The box of the patch searched against, and the gap band reported.
pub(super) struct HeldStations {
    held: Option<Aabb>,
    band: f64,
}

impl HeldStations {
    /// Against `s` over `w`; an unbounded window leaves every station in.
    pub(super) fn of(s: &SurfaceGeometry, w: ParamWindow, linear: f64) -> Self {
        Self {
            held: crate::validation::window_box(s, w),
            band: NEAR_MISS_FACTOR * linear,
        }
    }

    /// Whether the station `uv` of `s`, its grid's steps `(du, dv)`, lies
    /// too far from the patch to stand beside a contact.
    pub(super) fn misses(&self, s: &SurfaceGeometry, uv: (f64, f64), (du, dv): (f64, f64)) -> bool {
        let Some(held) = self.held.as_ref() else {
            return false;
        };
        let p = s.point_at(uv.0, uv.1);
        let step = p
            .distance_to(&s.point_at(uv.0 + du, uv.1))
            .max(p.distance_to(&s.point_at(uv.0, uv.1 + dv)));
        box_gap(held, p) > STEPS * step + self.band
    }
}

/// The distance from `p` to the box `b`, none inside it.
fn box_gap(b: &Aabb, p: Point3) -> f64 {
    let off = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).max(0.0);
    let (x, y, z) = (
        off(p.x, b.min.x, b.max.x),
        off(p.y, b.min.y, b.max.y),
        off(p.z, b.min.z, b.max.z),
    );
    (x * x + y * y + z * z).sqrt()
}
