//! A Gregory face as the Bézier patches of its exact rational form
//! (PK-1284).
//!
//! A G2-rounded box's corners are Gregory patches: bi-nonic Bézier
//! patches whose cells beside a corner blend two claims rationally
//! (`(wv² P_u + wu² P_v) / (wu² + wv²)`). With no patches the self
//! contact search could clear no pair holding one, and every such pair
//! sharing no vertex went to the shell search's projections from every
//! seed: 104 pairs of corner pieces and strips of one G2 block, a second
//! each, 70 s a boolean on a body that touches nothing. Each rectangular
//! variant has an exact rational Bézier form (the blend's denominators
//! cleared, their Bernstein coefficients non-negative, so its weights
//! are positive and the patch lies in the hull of its control points;
//! the vanishing weight at an activated corner is the corner point at
//! weight 1e-14), over the same `[0, 1]²` parameters, so the face is
//! held by that form's patches over its trim window exactly as a NURBS
//! face is. The triangular patch's form reparameterises the triangle
//! (its pcurves would not bound the window), and a dual-twist patch
//! whose claim pairs differ converts only to its midpoint form, which
//! does not hold it: neither has patches, and its pairs stay with the
//! search.

use popkern_core::geometry::gregory::GregoryPatch;
use popkern_core::geometry::nurbs_surface::NurbsSurface;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::topology::{BRep, FaceHandle};

use super::{Patch, face_patches};

/// The Bézier patches holding a face on the Gregory patch `g`, `None`
/// when its form has none that hold it.
pub(in super::super) fn gregory_face_patches(
    brep: &BRep,
    face: FaceHandle,
    g: &GregoryPatch,
) -> Option<Vec<Patch>> {
    face_patches(brep, face, &exact_form(g)?)
}

/// The exact rational Bézier form of a rectangular Gregory patch over
/// its own `[0, 1]²` parameters.
pub(in super::super) fn exact_form(g: &GregoryPatch) -> Option<NurbsSurface> {
    match g {
        GregoryPatch::Triangular(_) => return None,
        GregoryPatch::RectangularBiNonicDualTwist(r) if r.inner_cps.iter().any(|(a, b)| a != b) => {
            return None;
        }
        _ => {}
    }
    Some(SurfaceGeometry::Gregory(g.clone()).to_nurbs_in_range((0.0, 1.0), (0.0, 1.0)))
}

#[cfg(test)]
#[path = "self_contact_patches_gregory_tests.rs"]
mod tests;
