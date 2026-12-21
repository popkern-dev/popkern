//! PK-1413: a torus as OpenCASCADE writes it (one vertex, the two seam
//! circles as `SEAM_CURVE`s each used twice, one face) imports with its
//! loop round the chart: each seam's two uses on opposite sides of the
//! period, every fin starting where the last ended, as
//! `BRep::seam_whole_face` writes a torus. Every fin started at chart
//! point (0, 0) before: each seam's two uses both took its first pcurve,
//! and the loop held no chart area. Fixture written by
//! `cadquery-ocp` 7.7 (`BRepPrimAPI_MakeTorus(10, 3)`, AP214).

use popkern_core::topology::BRep;
use popkern_io::{StepImportOptions, import_step};

fn torus() -> BRep {
    let text = include_str!("fixtures/occ_torus.step");
    let imported = import_step(text.as_bytes(), &StepImportOptions::default()).expect("import");
    imported
        .document
        .products
        .iter()
        .flat_map(|p| p.shapes.iter())
        .flat_map(|s| s.solids.iter().cloned())
        .next()
        .expect("solid")
}

/// Each fin's pcurve sampled along its half-edge.
fn fin_samples(brep: &BRep) -> Vec<Vec<(f64, f64)>> {
    let face = brep.faces.keys().next().expect("face");
    let start = brep.loops[brep.faces[face].outer_loop].half_edge;
    let mut fins = Vec::new();
    let mut he = start;
    loop {
        let pcurve = brep.half_edges[he].pcurve.as_ref().expect("pcurve");
        let (t0, t1) = pcurve.parameter_range();
        fins.push(
            (0..=64)
                .map(|i| {
                    let p = pcurve.point_at(t0 + (t1 - t0) * i as f64 / 64.0);
                    (p.x, p.y)
                })
                .collect(),
        );
        he = brep.half_edges[he].next;
        if he == start {
            break;
        }
    }
    fins
}

#[test]
fn an_occ_torus_loop_runs_round_its_chart() {
    let brep = torus();
    assert_eq!(
        (brep.vertices.len(), brep.edges.len(), brep.faces.len()),
        (1, 2, 1),
        "V1 E2 F1"
    );
    let fins = fin_samples(&brep);
    assert_eq!(fins.len(), 4, "four seam uses");
    for (i, fin) in fins.iter().enumerate() {
        let end = fin[fin.len() - 1];
        let next = fins[(i + 1) % fins.len()][0];
        let gap = (end.0 - next.0).hypot(end.1 - next.1);
        assert!(
            gap < 1e-9,
            "fin {i} ends at {end:?}, the next starts at {next:?}"
        );
    }
    let ring: Vec<(f64, f64)> = fins
        .iter()
        .flat_map(|f| f[..f.len() - 1].iter().copied())
        .collect();
    let area = 0.5
        * (0..ring.len())
            .map(|i| {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum::<f64>();
    let tau = std::f64::consts::TAU;
    assert!(
        (area.abs() - tau * tau).abs() < 1e-6,
        "the loop bounds the whole chart: area {area}, want ±{}",
        tau * tau
    );
    assert!(brep.validate().is_ok(), "{:?}", brep.validate());
}

/// The imported torus meshes watertight and encloses 2π²Rr², and the
/// import records the lift.
#[test]
fn an_occ_torus_meshes_whole_and_says_what_was_lifted() {
    let text = include_str!("fixtures/occ_torus.step");
    let imported = import_step(text.as_bytes(), &StepImportOptions::default()).expect("import");
    assert!(
        imported
            .diagnostics
            .entries()
            .iter()
            .any(|d| d.message.contains("moved whole periods")),
        "the lift is recorded"
    );
    let brep = torus();
    // A 0.005 mm chord: the fixture is a millimetre part.
    let options = popkern_mesh::TessellationOptions {
        chord_height: 5e-6,
        ..Default::default()
    };
    let mesh = popkern_mesh::tessellate(&brep, &options).expect("mesh");
    assert_eq!(popkern_mesh::welded_open_edges(&mesh), 0, "watertight");
    let volume: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.vertices[i].position);
            (a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                + a.z * (b.x * c.y - b.y * c.x))
                / 6.0
        })
        .sum();
    let pi = std::f64::consts::PI;
    // The fixture is in millimetres; the kernel holds metres.
    let want = 2.0 * pi * pi * 10.0 * 9.0 * 1e-9;
    assert!(
        (volume.abs() - want).abs() < 5e-3 * want,
        "mesh volume {volume}, exact {want}"
    );
}
