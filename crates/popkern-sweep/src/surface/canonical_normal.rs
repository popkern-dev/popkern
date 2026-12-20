//! Whether a recognized canonical surface faces as the swept chart does.

use popkern_core::geometry::NurbsSurface;
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// Whether a recognized canonical surface's normal field agrees with
/// the authored NURBS frame normal (`du × dv`).
///
/// The sweep wires face loops and pcurves against the NURBS chart
/// (u = profile, v = path), whose frame normal is the face's outward
/// direction by construction. Canonical geometry carries its OWN
/// normal convention — a cylinder's `normal_at` points +radial no
/// matter which side the material lies on, so a CONCAVE profile arc
/// (material outside the circle) needs `orientation = false`. The
/// agreement is sampled at the chart midpoint with finite
/// differences, retrying on a coarse grid if the sample is
/// indecisive (degenerate spans).
pub(crate) fn canonical_normal_agreement(
    nurbs: &NurbsSurface,
    canonical: &SurfaceGeometry,
) -> bool {
    let samples = [
        (0.5, 0.5),
        (0.25, 0.5),
        (0.75, 0.5),
        (0.5, 0.25),
        (0.25, 0.25),
    ];
    for &(u, v) in &samples {
        let h = 1.0e-4;
        let p0 = nurbs.point_at(u, v);
        let pu = nurbs.point_at(u + h, v);
        let pv = nurbs.point_at(u, v + h);
        let du = pu - p0;
        let dv = pv - p0;
        let frame_normal = du.cross(&dv);
        let scale = du.length() * dv.length();
        // Relative to the frame's own scale (a length squared): a floor
        // of one square unit skipped every sample of a millimetre ball's
        // chart in metres, and the default convention served it inside
        // out.
        if frame_normal.length() < 1.0e-9 * scale {
            continue; // degenerate frame at this sample
        }
        let Some((cu, cv)) =
            popkern_core::geometry::uv_projection::project_point_to_uv(canonical, &p0)
        else {
            continue;
        };
        let canonical_normal = canonical.normal_at(cu, cv);
        let dot = frame_normal.dot(&canonical_normal);
        if dot.abs() > 1.0e-9 * frame_normal.length() * canonical_normal.length() {
            return dot > 0.0;
        }
    }
    // No decisive sample — keep the historical convention.
    true
}
