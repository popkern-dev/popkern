//! Exact divergence terms of sphere, cylinder, cone and torus faces
//! (PK-1186, PK-1455).
//!
//! On these surfaces a face's term `⅓ ∬ p · n dA` is a boundary
//! integral. With `c` a sphere's or torus's centre, a cylinder axis's
//! origin or a cone's apex, `p · n = c · n + (p − c) · n`, and the second
//! part depends on the chart's `v` alone: the radius on a sphere and a
//! cylinder, nothing on a cone (every point is the apex plus a generator
//! normal to `n`), `r + R·cos v` on a torus. The term is then
//! `⅓ (c · A ± M)`, with `A = ∬ n dA` the face's vector area, half its
//! loops' moments on the edge curves (Stokes), and `M` the integral of
//! that part over its pcurves ([`crate::face_green::radial_moment`]).
//! The measuring mesh supplies only two signs, each the sign of a sum
//! whose every facet contributes its own area with that sign: whether
//! the folded normal the loops run about points out of the mesh, and
//! whether the outward normal points away from the axis.
//!
//! The mesh's quadrature is what these faces were measured by, and it
//! misread them where the mesh does: beside a sphere's pole a ring
//! passing 1e-5 from it read the body's volume 4.8e-2 low, and one torus
//! face, its area exact, moved a body's volume 6.8e-6 between two builds
//! of it. It stands where a loop, a pcurve or a sign does not read.

use popkern_core::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::BRep;
use popkern_mesh::FaceMesh;

/// The exact term of a sphere, cylinder, cone or torus face, `None` for
/// other surfaces or where the loops, pcurves or mesh signs do not read.
pub(super) fn exact_face_term(brep: &BRep, fm: &FaceMesh, sof: &SurfaceOnFace) -> Option<f64> {
    // The point whose offset is radial, the axis it is radial to (none:
    // a sphere's centre), and the core circle's radius (a torus's).
    let (c, axis, core) = match &sof.geometry {
        SurfaceGeometry::Sphere { center, .. } => (*center, None, 0.0),
        SurfaceGeometry::Cylinder { origin, axis, .. } => (*origin, Some(*axis), 0.0),
        SurfaceGeometry::Cone { apex, .. } => (*apex, None, 0.0),
        SurfaceGeometry::Torus {
            center,
            axis,
            major_radius,
            ..
        } => (*center, Some(*axis), *major_radius),
        _ => return None,
    };
    let moment = crate::face_green::radial_moment(brep, fm.face)?;
    let loops = crate::planar_area::face_vector_area(brep, fm.face, c)?;
    // Σ ± facet area: the folded normal against the facet's (outward),
    // the radial direction against the facet's.
    let (mut out_sense, mut away, mut facets) = (0.0, 0.0, 0.0);
    for t in &fm.triangles {
        let [p, q, r] = t.map(|i| fm.vertices[i].position);
        let n2 = (q - p).cross(&(r - p)) * 0.5;
        let facet = n2.length();
        let Some(n) = n2.normalized() else {
            continue;
        };
        facets += facet;
        let corner = fm.vertices[t[0]].uv;
        if let Some(folded) = sof.folded_normal(corner.0, corner.1) {
            out_sense += facet * folded.dot(&n).signum();
        }
        let centroid = Point3::new(
            (p.x + q.x + r.x) / 3.0,
            (p.y + q.y + r.y) / 3.0,
            (p.z + q.z + r.z) / 3.0,
        );
        let offset = centroid - c;
        let radial = match axis {
            Some(a) => {
                let across = offset - a * offset.dot(&a);
                match across.normalized() {
                    Some(e) if core > 0.0 => offset - e * core,
                    _ => across,
                }
            }
            None => offset,
        };
        if let Some(radial) = radial.normalized() {
            away += facet * radial.dot(&n).signum();
        }
    }
    // Each sign must hold over most of the mesh's area.
    let decided = |s: f64| (s.abs() > 0.5 * facets).then(|| s.signum());
    let outward: Vec3 = loops * decided(out_sense)?;
    let radial = if moment == 0.0 {
        0.0
    } else {
        decided(away)? * moment
    };
    Some((c.x * outward.x + c.y * outward.y + c.z * outward.z + radial) / 3.0)
}
