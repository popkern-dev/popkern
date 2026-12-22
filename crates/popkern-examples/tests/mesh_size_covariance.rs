//! The mesher reads no length of its own (FD3 S4): a body and its chord
//! height made 2^k times larger mesh to the same triangles, 2^k times
//! larger. A power of two scales a double exactly, so what differs is a
//! length the mesher compared with a number of its own (a gate of a
//! millimetre, a weld of a micrometre) instead of the face, the edge or
//! the chord.
//!
//! The resolution is fixed, so the last digits of a projected boundary
//! point do differ, and on a dense NURBS face they decide a few
//! near-tied edge choices (`propeller`'s blades and `hex_bolt`'s thread:
//! up to 0.6% of a face's triangles). A face may differ by 1%.

use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;
use popkern_mesh::{TessellationOptions, TriMesh, tessellate};

/// Gallery scripts covering planes, quadrics, tori, NURBS walls, threads
/// and blend caps.
const SCRIPTS: &[&str] = &[
    "boss_plate",
    "bored_block",
    "chamfered_bracket",
    "coil_spring",
    "hex_bolt",
    "involute_gear",
    "keyed_shaft",
    "mixed_radius_corner",
    "parametric_plate",
    "polyhedral_dice",
    "project_box",
    "propeller",
    "pyramid_apex",
    "revolved_knob",
    "shelled_enclosure",
    "tapered_fillet",
    "threaded_stud",
];

/// How much of a face's triangles near-tied choices may change.
const TIES: f64 = 0.01;

/// A script's bodies and the metres in its length unit.
fn bodies(stem: &str) -> (Vec<BRep>, f64) {
    let path = format!(
        "{}/../popkern-rhai/examples/{stem}.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).expect("script");
    let mut host = popkern_rhai::ScriptHost::with_options(Default::default());
    let mut model = host
        .run(&source, stem)
        .expect("script runs")
        .model
        .expect("a model");
    let unit = model.length_unit().to_si(1.0);
    let parts = model.to_parts_all().expect("parts");
    (parts.into_iter().map(|p| p.brep().clone()).collect(), unit)
}

/// The faces whose triangle counts differ past [`TIES`].
fn differences(mesh: &TriMesh, larger: &TriMesh) -> Vec<String> {
    mesh.face_meshes
        .iter()
        .zip(&larger.face_meshes)
        .enumerate()
        .filter_map(|(i, (a, b))| {
            let (a, b) = (a.triangles.len(), b.triangles.len());
            (a.abs_diff(b) as f64 > TIES * a as f64)
                .then(|| format!("face {i}: {a} triangles, {b} when larger"))
        })
        .collect()
}

#[test]
fn a_larger_body_meshes_to_the_same_triangles() {
    let mut failures = Vec::new();
    for stem in SCRIPTS {
        let (bodies, unit) = bodies(stem);
        for (index, body) in bodies.iter().enumerate() {
            let options = TessellationOptions::display().in_length_unit(unit);
            let mesh = tessellate(body, &options).expect("mesh");
            for k in [7, 10] {
                let scale = 2f64.powi(k);
                let larger = body
                    .transform(&Transform3::scale_uniform(scale))
                    .expect("scale");
                let options = TessellationOptions::display().in_length_unit(unit * scale);
                let mesh_larger = tessellate(&larger, &options).expect("larger mesh");
                for face in differences(&mesh, &mesh_larger) {
                    failures.push(format!("{stem}#{index} x2^{k} {face}"));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The control: a chord left at the smaller body's length is a length
/// that did not scale, and the comparison sees it.
#[test]
fn a_chord_that_does_not_scale_is_seen() {
    let (bodies, unit) = bodies("revolved_knob");
    let options = TessellationOptions::display().in_length_unit(unit);
    let mesh = tessellate(&bodies[0], &options).expect("mesh");
    let larger = bodies[0]
        .transform(&Transform3::scale_uniform(128.0))
        .expect("scale");
    let mesh_larger = tessellate(&larger, &options).expect("larger mesh");
    assert!(!differences(&mesh, &mesh_larger).is_empty());
}
