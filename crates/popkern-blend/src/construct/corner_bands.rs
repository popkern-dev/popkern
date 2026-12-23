//! The matching bands of a corner blend, read relative to the corner.
//!
//! Setback arcs, cap rims and ring junctions are matched to faces, edges
//! and vertices within bands of a few thousandths of the corner. Stated
//! as lengths they were right for the 0.1 m rounds they were tuned on
//! and wrong elsewhere: on a 1 mm round a 5 mm band bound a setback arc
//! to a face one whole radius away, so a 10 mm cube took another cap
//! than a 1 m one and a 1 mm cube declined (PK-1450). A band here is a
//! length on that tuned corner, scaled to the corner in hand, and never
//! under the resolution's reach.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::gregory::GregoryPatch;
use popkern_core::geometry::{NurbsCurve, Point3};

/// Chord of a quarter arc of the 0.1 m round the bands were tuned on.
const TUNED_ARC_CHORD: f64 = 0.141;
/// Extent of that round's cap at a cube corner (0.1 √3).
const TUNED_CAP_EXTENT: f64 = 0.173;

/// Diagonal of a cap's smallest patch, midway over the corners the fan's
/// bands were tuned on: 0.029 at the cube corner of 0.1 m rounds, 0.068
/// where rounds of 0.05, 0.2 and 0.3 m meet.
const TUNED_PATCH_EXTENT: f64 = 0.058;

/// How large a corner is, against the one its bands were tuned on.
#[derive(Clone, Copy)]
pub(crate) struct CornerSize(f64);

impl CornerSize {
    /// Read off an arc or rail of the corner between its two ends.
    pub(crate) fn of_chord(a: &Point3, b: &Point3) -> Self {
        Self(a.distance_to(b) / TUNED_ARC_CHORD)
    }

    /// [`Self::of_chord`] of a whole curve.
    pub(crate) fn of_curve(curve: &NurbsCurve) -> Self {
        let (t0, t1) = curve.parameter_range();
        Self::of_chord(&curve.point_at(t0), &curve.point_at(t1))
    }

    /// Read off points spread over the whole cap.
    pub(crate) fn of_cap(points: impl IntoIterator<Item = Point3>) -> Self {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in points {
            for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
        }
        if lo[0] > hi[0] {
            return Self(0.0);
        }
        let extent =
            Point3::new(lo[0], lo[1], lo[2]).distance_to(&Point3::new(hi[0], hi[1], hi[2]));
        Self(extent / TUNED_CAP_EXTENT)
    }

    /// Read off a fan of cap patches, by the smallest: a band that suits
    /// a thin strip's patches holds beside its wide neighbours too.
    pub(crate) fn of_fan(patches: &[GregoryPatch]) -> Self {
        let extent = patches
            .iter()
            .filter_map(GregoryPatch::binonic_grid)
            .map(|g| {
                let (a, b, c, d) = (g[0][0], g[0][9], g[9][0], g[9][9]);
                a.distance_to(&d).max(b.distance_to(&c))
            })
            .fold(f64::INFINITY, f64::min);
        Self(if extent.is_finite() {
            extent / TUNED_PATCH_EXTENT
        } else {
            0.0
        })
    }

    /// The band that is `on_tuned_corner` metres on the tuned corner.
    pub(crate) fn band(self, on_tuned_corner: f64) -> f64 {
        (self.0 * on_tuned_corner).max(10.0 * popkern_core::resolution::linear())
    }
}
