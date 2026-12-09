//! The per-face-pair memo the clip's pierce machinery shares across a
//! pair's records.

use popkern_core::geometry::Point3;
use popkern_core::topology::{BRep, FaceHandle};

/// Per-face-pair memo of the pierce junction inventory: for each
/// (side, face_x, other_face), the refined edge×surface junction
/// POINTS of `face_x`'s trim boundary against the other face's
/// surface. The inventory is RECORD-INDEPENDENT, but the tuned clip
/// recomputed it per record — a multi-wrap thread flank carries one
/// record per wrap, so the same boundary-coil × shank intersections
/// (each a dense solve over an O(turns)-span coil edge, plus
/// triple-point refinement) were re-derived ~turns times per pair:
/// the intersection stage's ~N^1.8 term (PK-511, stack-sampled:
/// `pierce_crossing_params` → `intersect_surface_curve` under
/// `clip_and_classify`). One cache lives per face-pair task; the
/// inventory is a memo of a deterministic function, so it cannot change
/// any answer. The cache also carries the junctions the pair's
/// boundary-coincident windows were pinned to, for the endpoint
/// refinement to leave alone.
#[derive(Default)]
pub(crate) struct PierceInventoryCache {
    points: std::collections::BTreeMap<(bool, FaceHandle, FaceHandle), Vec<Point3>>,
    /// The junctions a boundary-coincident stretch's window was pinned
    /// to (`clip_boundary_coincident`): bisected exactly onto the three
    /// surfaces, they are not refined.
    boundary_coincident: Vec<Point3>,
}

impl PierceInventoryCache {
    /// The refined junction points of `face_x`'s boundary edges
    /// against `other_face`'s surface (see the struct doc). Computed
    /// once per (side, face pair); the per-record projection and
    /// gating stay in [`pierce_crossing_params`].
    pub(super) fn junction_points(
        &mut self,
        brep_x: &BRep,
        face_x: FaceHandle,
        other_brep: &BRep,
        other_face: FaceHandle,
        x_is_a: bool,
    ) -> Vec<Point3> {
        if let Some(points) = self.points.get(&(x_is_a, face_x, other_face)) {
            return points.clone();
        }
        let points = super::clip_pierce_windows::compute_junction_points(
            brep_x, face_x, other_brep, other_face,
        );
        self.points
            .insert((x_is_a, face_x, other_face), points.clone());
        points
    }

    /// Records the junctions a boundary-coincident window was pinned to.
    pub(super) fn record_boundary_coincident(&mut self, points: impl IntoIterator<Item = Point3>) {
        self.boundary_coincident.extend(points);
    }

    /// Whether `p` is a junction a boundary-coincident window was
    /// pinned to, to a thousandth of `linear`: such an end lies on the
    /// three surfaces exactly, and the stretch behind it lies within the
    /// tolerance of all three, so the endpoint refinement's edge x
    /// surface solve sees one graze there and would drag both ends of
    /// the window onto it (1513).
    pub(crate) fn is_boundary_coincident_end(&self, p: &Point3, linear: f64) -> bool {
        self.boundary_coincident
            .iter()
            .any(|q| q.distance_to(p) <= 1.0e-3 * linear)
    }
}
