//! The curves two faces meet in, cut to both: what a section, an imprint
//! and a body's scan of itself ask for.
//!
//! Every pair is answered. One the solver gives up on, or a face with no
//! surface, declines by name: a pair passed over is a line missing from the
//! answer with nothing said.

use popkern_core::error::{CoreError, ValidationError};
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::intersection::surface_surface::{
    SurfaceSurfaceIntersection, intersect_surfaces,
};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use crate::chains::PairCutter;
use crate::coincidence::detect::detect_coincidences;
use crate::error::BoolError;
use crate::intersect::{bounded_parameter_range, compute_face_aabbs};

/// Where two faces meet.
#[derive(Debug, Default)]
pub(super) struct PairCurves {
    /// The curves, each cut to both faces.
    pub curves: Vec<CurveOnSurface>,
    /// Areas where the two surfaces are one: no curve, the caller's to
    /// answer.
    pub areas: usize,
}

/// A curve two bodies meet in, and the face of each it lies on.
pub(super) struct Meeting {
    pub curve: CurveOnSurface,
    pub faces: (FaceHandle, FaceHandle),
}

/// The curves faces `(a, face_a)` and `(b, face_b)` meet in.
///
/// # Errors
///
/// A face without a surface ([`BoolError::CoreError`]), a pair the solver gives
/// up on ([`BoolError::IntersectionFailed`]), a curve that could not be cut
/// to its faces ([`BoolError::CurveNotCut`]).
pub(super) fn pair_curves(
    (a, face_a): (&BRep, FaceHandle),
    (b, face_b): (&BRep, FaceHandle),
    tolerance: &Tolerance,
) -> Result<PairCurves, BoolError> {
    let (sa, sb) = (surface(a, face_a)?, surface(b, face_b)?);
    let (ua, va) = bounded_parameter_range(a, face_a, sa);
    let (ub, vb) = bounded_parameter_range(b, face_b, sb);
    let met = intersect_surfaces(sa, ua, va, sb, ub, vb, tolerance).map_err(|reason| {
        BoolError::IntersectionFailed {
            face_a,
            face_b,
            reason: Box::new(reason),
        }
    })?;
    let mut curves = Vec::new();
    for met in &met.intersections {
        match met {
            SurfaceSurfaceIntersection::Curve(curve) => curves.push(&**curve),
            SurfaceSurfaceIntersection::CoincidentRegion { .. } => {}
        }
    }
    let cut = PairCutter::new((a, face_a), (b, face_b), tolerance).cut(&curves);
    let cut = cut.map_err(|why| BoolError::CurveNotCut {
        faces: (face_a, face_b),
        why,
    })?;
    Ok(PairCurves {
        areas: met.intersections.len() - curves.len(),
        curves: cut.into_iter().flat_map(|c| c.kept).collect(),
    })
}

/// Every curve bodies `a` and `b` meet in, and how many pairs of faces were
/// near enough to ask. Faces that are one place meet in an area, whose
/// outline the faces beside them draw.
///
/// # Errors
///
/// As [`pair_curves`].
pub(super) fn meetings(
    a: &BRep,
    b: &BRep,
    tolerance: &Tolerance,
) -> Result<(Vec<Meeting>, usize), BoolError> {
    // A face with no surface has no box, so no pair would ask for it.
    for (body, face) in [a, b]
        .iter()
        .flat_map(|b| b.faces.keys().map(move |f| (b, f)))
    {
        surface(body, face)?;
    }
    let (boxes_a, boxes_b) = (compute_face_aabbs(a), compute_face_aabbs(b));
    let one_place = detect_coincidences(a, b, &boxes_a, &boxes_b, tolerance).face_overlaps;
    let mut found = Vec::new();
    let mut asked = 0;
    for (face_a, box_a) in &boxes_a {
        for (face_b, box_b) in &boxes_b {
            if !box_a.overlaps(box_b, tolerance.linear()) {
                continue;
            }
            asked += 1;
            if one_place
                .iter()
                .any(|o| (o.face_a, o.face_b) == (*face_a, *face_b))
            {
                continue;
            }
            let faces = (*face_a, *face_b);
            let met = pair_curves((a, *face_a), (b, *face_b), tolerance)?;
            found.extend(met.curves.into_iter().map(|curve| Meeting { curve, faces }));
        }
    }
    Ok((found, asked))
}

fn surface(body: &BRep, face: FaceHandle) -> Result<&SurfaceGeometry, BoolError> {
    let on = body.faces.get(face).and_then(|f| f.surface.as_ref());
    let on = on.ok_or(CoreError::Validation(ValidationError::MissingSurface {
        face,
    }))?;
    Ok(&on.geometry)
}
