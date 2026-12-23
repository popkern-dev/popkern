//! A G2-rounded cube takes the same corner caps at every size (PK-1450).
//!
//! The setback matching bands were lengths tuned on 0.1 m rounds. On a
//! 1 mm round the 5 mm band bound a setback arc to a face one radius
//! away: a 10 mm cube took 48 cap patches where a 1 m one takes 96, in
//! twice the time, and a 1 mm cube declined with 71 edges off their
//! faces. The bands now scale with the corner (`corner_bands`).

use popkern_blend::{ContinuityLevel, FilletOptions, FilletRadius, FilletSpec, fillet_edges};
use popkern_core::geometry::{SurfaceGeometry, Transform3};
use popkern_core::topology::BRep;

/// Cap patches of the G2-rounded cube of side `size`.
fn cap_patches(size: f64) -> usize {
    let cube = BRep::unit_cube()
        .unwrap()
        .transform(&Transform3::scale_uniform(size))
        .unwrap();
    let specs: Vec<_> = cube
        .edges
        .keys()
        .map(|edge| FilletSpec {
            edge,
            radius: FilletRadius::Constant(0.1 * size),
        })
        .collect();
    let options = FilletOptions {
        continuity: ContinuityLevel::G2,
        ..FilletOptions::default()
    };
    let result = fillet_edges(&cube, &specs, &options, None)
        .unwrap_or_else(|e| panic!("a {size} m cube declined: {e}"));
    result.brep.validate().expect("valid");
    result
        .brep
        .faces
        .values()
        .filter_map(|f| f.surface.as_ref())
        .filter(|s| matches!(s.geometry, SurfaceGeometry::Gregory(_)))
        .count()
}

#[test]
fn a_g2_cube_takes_the_same_corner_caps_at_every_size() {
    let metre = cap_patches(1.0);
    for size in [0.01, 0.001] {
        assert_eq!(
            cap_patches(size),
            metre,
            "a {size} m cube against a 1 m one"
        );
    }
}
