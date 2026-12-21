//! STEP assembly import corpus measurement (PK-631, design §8.3).
//!
//!     cargo run --release -p popkern-assembly --example step_corpus -- <dir> [report.md]
//!
//! For every `.stp`/`.step` file in `<dir>`: import it as an assembly
//! and record what loaded — products, occurrences placed against the
//! file's `NEXT_ASSEMBLY_USAGE_OCCURRENCE` count, solids recorded
//! against the file's `MANIFOLD_SOLID_BREP` count, refused solids and
//! occurrences, part occurrences against OpenCASCADE's (XCAF, when the
//! OCP oracle is installed), how many part bodies tessellate
//! watertight, and how many of those match a solid OpenCASCADE reads
//! from the file (same face count, volume within 1.5 %; PK-649 — a
//! watertight mesh of the wrong region or winding is not correct).
//! Prints a markdown table (and writes it to the report path when
//! given).

use popkern_core::tolerance::Tolerance;
use std::path::{Path, PathBuf};
use std::process::Command;

use popkern_assembly::Assembly;

struct Row {
    file: String,
    ok: Result<(), String>,
    nauo: usize,
    msb: usize,
    products: usize,
    parts: usize,
    occurrences: usize,
    occ_occurrences: Option<usize>,
    solids: usize,
    refused_solids: usize,
    refused_instances: usize,
    bodies: usize,
    watertight: usize,
    /// Watertight bodies matching an OCC solid; `None` without the oracle.
    volume_matched: Option<usize>,
    ms: u128,
}

fn count(text: &str, entity: &str) -> usize {
    text.matches(&format!("{entity}(")).count()
}

fn occ_occurrences(path: &Path) -> Option<usize> {
    let python = PathBuf::from(std::env::var("HOME").ok()?).join("venvs/ocp/bin/python");
    let script =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/occ-oracle/occ_assembly.py");
    if !python.exists() {
        return None;
    }
    let out = Command::new(python).arg(script).arg(path).output().ok()?;
    let report: serde_json::Value = serde_json::from_slice(&out.stdout).ok()?;
    report["instances"].as_array().map(Vec::len)
}

/// Every solid OpenCASCADE reads from the file as (faces, volume);
/// `None` when the OCP oracle is not installed.
fn occ_solids(path: &Path) -> Option<Vec<(usize, f64)>> {
    let python = PathBuf::from(std::env::var("HOME").ok()?).join("venvs/ocp/bin/python");
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/occ-oracle/occ_solids.py");
    if !python.exists() {
        return None;
    }
    let out = Command::new(python).arg(script).arg(path).output().ok()?;
    let report: serde_json::Value = serde_json::from_slice(&out.stdout).ok()?;
    let rows = report["solids"].as_array()?;
    Some(
        rows.iter()
            .filter_map(|r| Some((r["faces"].as_u64()? as usize, r["volume"].as_f64()?)))
            .collect(),
    )
}

/// The mesh's enclosed volume (outward winding positive).
fn mesh_volume(mesh: &popkern_mesh::TriMesh) -> f64 {
    mesh.triangles
        .iter()
        .map(|t| {
            let (a, b, c) = (
                mesh.vertices[t[0]].position,
                mesh.vertices[t[1]].position,
                mesh.vertices[t[2]].position,
            );
            (a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                + a.z * (b.x * c.y - b.y * c.x))
                / 6.0
        })
        .sum()
}

/// Whether a watertight body matches one of OCC's solids: the same
/// face count and a mesh volume within 1.5 %. Small parts whose chord
/// sag alone exceeds that at the default chord height are re-measured
/// at a tenth of it (4pinplug's pins: 8 % low at 0.005, matched at
/// 0.0005).
fn matches_occ(brep: &popkern_core::topology::BRep, volume: f64, occ: &[(usize, f64)]) -> bool {
    // A body of several solids (a non-manifold shell imported as pieces
    // meeting at contacts, PK-980) matches when every piece matches one
    // of OpenCASCADE's solids.
    if brep.solid_regions().len() > 1 {
        return popkern_bool::pieces::piece_bodies(brep).is_ok_and(|pieces| {
            pieces.iter().all(|piece| {
                popkern_mesh::tessellate(piece, &popkern_mesh::TessellationOptions::default())
                    .is_ok_and(|m| matches_occ(piece, mesh_volume(&m), occ))
            })
        });
    }
    let faces = brep.faces.len();
    let near = |v: f64| {
        occ.iter()
            .any(|&(f, o)| f == faces && (v - o).abs() <= 0.015 * o.abs().max(1e-12))
    };
    if near(volume) {
        return true;
    }
    let fine = popkern_mesh::TessellationOptions {
        chord_height: 0.1 * popkern_mesh::TessellationOptions::default().chord_height,
        ..Default::default()
    };
    popkern_mesh::tessellate(brep, &fine).is_ok_and(|m| near(mesh_volume(&m)))
}

fn measure(path: &Path) -> Row {
    let file = path
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default();
    let bytes = std::fs::read(path).unwrap_or_default();
    let text = String::from_utf8_lossy(&bytes);
    let mut row = Row {
        file: file.clone(),
        ok: Ok(()),
        nauo: count(&text, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"),
        msb: count(&text, "MANIFOLD_SOLID_BREP"),
        products: 0,
        parts: 0,
        occurrences: 0,
        occ_occurrences: occ_occurrences(path),
        solids: 0,
        refused_solids: 0,
        refused_instances: 0,
        bodies: 0,
        watertight: 0,
        volume_matched: None,
        ms: 0,
    };
    let occ = occ_solids(path);
    let mut matched = 0;
    let started = popkern_core::time::Stopwatch::start();
    let stem = path
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    match Assembly::from_step_bytes(&bytes, &stem) {
        Err(e) => row.ok = Err(e.to_string()),
        Ok((mut assembly, report)) => {
            row.products = report.products;
            row.parts = report.parts;
            row.occurrences = assembly.leaves().len();
            row.solids = report.solids;
            row.refused_solids = report.refused_solids.len();
            row.refused_instances = report.refused_instances.len();
            for line in report
                .refused_solids
                .iter()
                .chain(&report.refused_instances)
                .take(4)
            {
                eprintln!("  {file}: {line}");
            }
            // Per part: a part whose bodies will not validate as parts
            // counts as not watertight (one bad part must not hide the rest).
            for (_, model) in assembly.part_models_mut() {
                match model.to_parts_all() {
                    Ok(parts) => {
                        for part in parts {
                            row.bodies += 1;
                            census_line(&file, row.bodies, part.brep());
                            if let Ok(mesh) = popkern_mesh::tessellate(
                                part.brep(),
                                &popkern_mesh::TessellationOptions::default(),
                            ) && popkern_mesh::welded_open_edges(&mesh) == 0
                            {
                                row.watertight += 1;
                                if let Some(occ) = &occ {
                                    let volume = mesh_volume(&mesh);
                                    if matches_occ(part.brep(), volume, occ) {
                                        matched += 1;
                                    } else {
                                        eprintln!(
                                            "  {file}: watertight body with {} faces in {} solid(s), volume {volume:.6}, matches no OpenCASCADE solid{}",
                                            part.brep().faces.len(),
                                            part.brep().solid_regions().len(),
                                            popkern_bool::pieces::piece_bodies(part.brep())
                                                .err()
                                                .map(|e| format!(" (pieces: {e})"))
                                                .unwrap_or_default()
                                        );
                                    }
                                }
                            }
                        }
                    }
                    Err(_) => row.bodies += model.alive_bodies().len().max(1),
                }
            }
        }
    }
    row.volume_matched = occ.map(|_| matched);
    row.ms = started.elapsed().map_or(0, |d| d.as_millis());
    row
}

/// `STEP_CENSUS=<file>` appends each imported body's stamp census as a
/// JSON line (`STEP_CENSUS_AUDIT=1` adds the measure's audit;
/// tolerant-modeling-foundations T0).
fn census_line(file: &str, body: usize, brep: &popkern_core::topology::BRep) {
    use std::io::Write as _;
    let Ok(path) = std::env::var("STEP_CENSUS") else {
        return;
    };
    let c = if std::env::var("STEP_CENSUS_AUDIT").is_ok_and(|v| v == "1") {
        brep.tolerance_census_audited()
    } else {
        brep.tolerance_census()
    };
    let cut = if std::env::var("STEP_CUT").is_ok_and(|v| v == "1") {
        plane_cut(brep)
    } else {
        String::new()
    };
    let line = serde_json::json!({ "file": file, "body": body, "census": c, "cut": cut });
    if let Ok(mut out) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = writeln!(out, "{line}");
    }
}

/// The body cut by the plane x = its box's centre (a boolean against a
/// half-space box): `ok` when the result validates with a positive
/// volume, else why not (tolerant-modeling-foundations T6: vertex
/// identity on imported tolerances).
fn plane_cut(brep: &popkern_core::topology::BRep) -> String {
    use popkern_core::geometry::{Point3, Vec3};
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in brep.vertices.values() {
        for (i, c) in [v.position.x, v.position.y, v.position.z]
            .into_iter()
            .enumerate()
        {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    if !lo[0].is_finite() {
        return "empty".into();
    }
    let m = (0..3).map(|i| hi[i] - lo[i]).fold(0.0, f64::max).max(1e-3);
    let cx = 0.5 * (lo[0] + hi[0]);
    let profile = [
        Point3::new(cx, lo[1] - m, lo[2] - m),
        Point3::new(hi[0] + m, lo[1] - m, lo[2] - m),
        Point3::new(hi[0] + m, hi[1] + m, lo[2] - m),
        Point3::new(cx, hi[1] + m, lo[2] - m),
    ];
    let tool = match popkern_core::topology::BRep::prism(
        &profile,
        Vec3::new(0.0, 0.0, 1.0),
        hi[2] - lo[2] + 2.0 * m,
    ) {
        Ok(t) => t,
        Err(e) => return format!("tool: {e}"),
    };
    match popkern_bool::boolean(
        popkern_bool::BoolOperation::Subtraction,
        brep.clone(),
        tool,
        Tolerance::default(),
        None,
    ) {
        Ok(r) if r.faces.is_empty() => "empty result".into(),
        Ok(r) => match r.validate() {
            Ok(()) => "ok".into(),
            Err(e) => format!("invalid: {e}"),
        },
        Err(e) => format!("declined: {e}"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(dir) = args.get(1) else {
        eprintln!("usage: step_corpus <dir> [report.md]");
        std::process::exit(2);
    };
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .map(|d| d.filter_map(|e| e.ok().map(|e| e.path())).collect())
        .unwrap_or_default();
    files.retain(|p| {
        p.extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("stp") || e.eq_ignore_ascii_case("step"))
    });
    files.sort();
    let mut table = String::from(
        "| file | loaded | products | NAUO in file | part occurrences (ours / OCC) | solids recorded / MSB in file | refused solids | refused occurrences | watertight bodies | of which OCC-volume-matched | ms |\n|---|---|---|---|---|---|---|---|---|---|---|\n",
    );
    let (mut loaded, mut complete) = (0, 0);
    let (mut watertight, mut matched, mut bodies) = (0, 0, 0);
    for path in &files {
        let r = measure(path);
        let occ = r
            .occ_occurrences
            .map(|n| n.to_string())
            .unwrap_or_else(|| "–".into());
        let ok = match &r.ok {
            Ok(()) => {
                loaded += 1;
                if r.refused_solids == 0
                    && r.refused_instances == 0
                    && r.occ_occurrences.is_none_or(|n| n == r.occurrences)
                {
                    complete += 1;
                }
                "yes".to_string()
            }
            Err(e) => format!("no: {}", e.chars().take(80).collect::<String>()),
        };
        watertight += r.watertight;
        bodies += r.bodies;
        matched += r.volume_matched.unwrap_or(0);
        table.push_str(&format!(
            "| {} | {} | {} | {} | {} / {} | {} / {} | {} | {} | {}/{} | {} | {} |\n",
            r.file,
            ok,
            r.products,
            r.nauo,
            r.occurrences,
            occ,
            r.solids,
            r.msb,
            r.refused_solids,
            r.refused_instances,
            r.watertight,
            r.bodies,
            r.volume_matched
                .map(|m| format!("{m}/{}", r.watertight))
                .unwrap_or_else(|| "–".into()),
            r.ms
        ));
    }
    let summary = format!(
        "\n{loaded}/{} files loaded; {complete}/{} complete (every solid recorded, every occurrence placed, occurrence count equal to OpenCASCADE's); {watertight}/{bodies} bodies watertight, {matched} of them matching an OpenCASCADE solid's volume.\n",
        files.len(),
        files.len()
    );
    table.push_str(&summary);
    print!("{table}");
    if let Some(out) = args.get(2) {
        let _ = std::fs::write(out, &table);
    }
}
