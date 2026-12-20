//! The G2 gate reads a blend's continuity the same at every size (FD3
//! S3): a curvature jump is 1/length, so the bar is relative to the
//! bending beside each seam. Under the absolute 5e-2 per unit it
//! replaced, a square pyramid apex filleted G2 certified G2 at a metre
//! and G1 at 40 mm (2 mm rounds), where every jump reads 25 times
//! larger. (A thousand times smaller, 0.05 mm rounds, the corner
//! declines on blend length floors: PK-1450.)

use std::collections::BTreeSet;

use popkern_blend::blend_continuity_evidence::{
    BlendContinuityEvidence, ContinuityGates, measure_blend_continuity_evidence,
};
use popkern_blend::{ContinuityLevel, FilletOptions, FilletRadius, FilletSpec, fillet_edges};
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// The G2 evidence of the square pyramid's apex (h 0.8, r 0.05), the
/// whole scene scaled by `k`.
fn apex_evidence(k: f64) -> BlendContinuityEvidence {
    let tol = Tolerance::default();
    let body = BRep::n_gonal_pyramid(4, 1.0, 0.8, tol)
        .and_then(|b| b.transform(&Transform3::scale_uniform(k)))
        .expect("pyramid");
    let apex = body
        .vertices
        .iter()
        .max_by(|a, b| a.1.position.z.total_cmp(&b.1.position.z))
        .map(|(v, _)| v)
        .expect("apex");
    let mut edges: Vec<_> = body
        .half_edges
        .values()
        .filter(|he| he.origin == apex)
        .map(|he| he.edge)
        .collect();
    edges.sort();
    edges.dedup();
    let specs: Vec<FilletSpec> = edges
        .iter()
        .map(|&edge| FilletSpec {
            edge,
            radius: FilletRadius::Constant(0.05 * k),
        })
        .collect();
    let options = FilletOptions {
        continuity: ContinuityLevel::G2,
        ..Default::default()
    };
    let result = fillet_edges(&body, &specs, &options, tol, None).expect("fillet");
    let pre: BTreeSet<FaceHandle> = body.faces.keys().collect();
    let blend: Vec<FaceHandle> = result
        .brep
        .faces
        .keys()
        .filter(|f| !pre.contains(f))
        .collect();
    measure_blend_continuity_evidence(
        &result.brep,
        &blend,
        ContinuityLevel::G2,
        &ContinuityGates::commercial(),
        33,
    )
}

#[test]
fn a_g2_apex_certifies_g2_at_every_size() {
    let gates = ContinuityGates::commercial();
    let whole = apex_evidence(1.0);
    let small = apex_evidence(0.04);
    assert_eq!(whole.certified_achieved, Some(ContinuityLevel::G2));
    assert_eq!(small.certified_achieved, Some(ContinuityLevel::G2));
    // The bending scales as the jumps do: about 25 times on the small
    // body (20.9 measured: the corner cap's fit is not exactly the same
    // shape at both sizes, its construction keeping length floors).
    let bending = |e: &BlendContinuityEvidence| {
        e.seams
            .iter()
            .filter(|s| s.gated)
            .map(|s| s.curvature_scale)
            .fold(0.0, f64::max)
    };
    let ratio = bending(&small) / bending(&whole);
    assert!((15.0..35.0).contains(&ratio), "bending ratio {ratio}");
    // The recorded failing state: under the absolute 5e-2 per unit the
    // small body's worst classified jump would read G1.
    let worst = small
        .seams
        .iter()
        .filter(|s| s.gated)
        .map(|s| s.classified_residuals(&gates).2)
        .fold(0.0, f64::max);
    assert!(
        worst > 5e-2,
        "the absolute bar would pass the small body too: worst {worst:.3e}"
    );
}
