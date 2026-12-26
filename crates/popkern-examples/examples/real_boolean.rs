//! Run one recorded boolean of a real part again, and compare it with
//! OpenCASCADE's of the same operands.
//!
//!     POPKERN_BOOLEAN_OPERANDS=<dir> popkern run part.rhai
//!     real_boolean <dir>/<operands>.json <work dir>
//!
//! Prints one JSON line: the operation, what popkern served or why it
//! declined, its time alone, both kernels' volumes, and a verdict:
//! `agree`, `differ`, `invalid`, `declined`, or `alone` where
//! OpenCASCADE gives no valid answer of its own.

use std::path::{Path, PathBuf};
use std::time::Instant;

use popkern_bool::{BoolOperation, boolean};
use popkern_core::topology::BRep;
use popkern_measure::body_volume;
use serde_json::{Value, json};

/// The volumes agree within this part of the smaller operand's: STEP
/// carries fitted curves, and each kernel integrates its own.
const AGREES: f64 = 1.0e-4;

type Failure = Box<dyn std::error::Error>;

fn export(brep: &BRep, path: &Path) -> Result<(), Failure> {
    let doc = popkern_io::StepDocument {
        products: vec![popkern_io::StepProductNode {
            name: "operand".into(),
            id: "OPERAND".into(),
            children: vec![],
            shapes: vec![std::sync::Arc::new(popkern_io::ShapeRep {
                kind: popkern_io::ShapeRepKind::AdvancedBrep,
                solids: vec![brep.clone()],
                context: popkern_io::RepresentationContext::default(),
                non_brep_items: vec![],
            })],
            metadata: popkern_io::ProductMetadata::default(),
        }],
        roots: vec![0],
        units: popkern_io::UnitContext::default(),
        opaque_bag: popkern_io::OpaqueBag::default(),
    };
    popkern_io::export_step_file(&doc, path, &popkern_io::StepExportOptions::default())?;
    Ok(())
}

/// OpenCASCADE's answer for `op` over the files, or one file as it reads it.
fn opencascade(op: &str, files: &[&Path]) -> Option<Value> {
    let python = PathBuf::from(std::env::var_os("HOME")?).join("venvs/ocp/bin/python");
    let tool = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/occ-oracle/occ_fuse.py");
    let out = std::process::Command::new(python)
        .arg(tool)
        .args(["--op", op])
        .args(files)
        .output()
        .ok()?;
    serde_json::from_slice(&out.stdout).ok()
}

/// The volume `body`'s display mesh encloses.
fn mesh_volume(body: &BRep) -> Option<f64> {
    let options = popkern_mesh::TessellationOptions::display_of(body);
    let mesh = popkern_mesh::tessellate(body, &options).ok()?;
    let six: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.vertices[i].position);
            a.x * (b.y * c.z - b.z * c.y)
                + a.y * (b.z * c.x - b.x * c.z)
                + a.z * (b.x * c.y - b.y * c.x)
        })
        .sum();
    Some(six / 6.0)
}

/// Witnesses to a disagreement that share neither kernel's boolean: each
/// body's volume by its trims, by its mesh and as OpenCASCADE reads it,
/// and how far the operation and its complement miss the first operand.
fn witnesses(
    op: BoolOperation,
    (a, b): (&BRep, &BRep),
    served: &BRep,
    work: &Path,
    name: &str,
) -> Result<Value, Failure> {
    let mut out = json!({});
    for (side, body) in [("a", a), ("b", b), ("result", served)] {
        let path = work.join(format!("{name}-witness-{side}.step"));
        export(body, &path)?;
        let read = opencascade("fuse", &[&path]);
        std::fs::remove_file(&path)?;
        out[side] = json!({
            "trims": body_volume(body)?,
            "mesh": mesh_volume(body),
            "opencascade": read.map(|r| json!([r["volume"], r["valid"]])),
        });
    }
    let rest = match op {
        BoolOperation::Subtraction => BoolOperation::Intersection,
        _ => BoolOperation::Subtraction,
    };
    let whole = match op {
        BoolOperation::Union => body_volume(served)? - body_volume(b)?,
        _ => body_volume(served)?,
    };
    out["missed"] = match boolean(rest, a.clone(), b.clone()) {
        // A union less B is A less B itself.
        Ok(other) if op == BoolOperation::Union => json!(whole - body_volume(&other)?),
        Ok(other) => json!(whole + body_volume(&other)? - body_volume(a)?),
        Err(e) => json!(e.to_string()),
    };
    Ok(out)
}

fn main() -> Result<(), Failure> {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [file, work] = args.as_slice() else {
        return Err("usage: real_boolean <operands.json> <work dir>".into());
    };
    let mut stored: Value = serde_json::from_slice(&std::fs::read(file)?)?;
    let a: BRep = serde_json::from_value(stored["a"].take())?;
    let b: BRep = serde_json::from_value(stored["b"].take())?;
    let (op, theirs) = match stored["op"].as_str() {
        Some("Union") => (BoolOperation::Union, "fuse"),
        Some("Intersection") => (BoolOperation::Intersection, "common"),
        Some("Subtraction") => (BoolOperation::Subtraction, "cut"),
        other => return Err(format!("no such operation: {other:?}").into()),
    };
    let name = file.file_stem().unwrap_or_default().to_string_lossy();
    let smaller = body_volume(&a)?.abs().min(body_volume(&b)?.abs());
    let faces = [a.faces.len(), b.faces.len()];
    let start = Instant::now();
    let served = boolean(op, a.clone(), b.clone());
    let ms = start.elapsed().as_millis();
    let mut row = json!({"name": name, "op": theirs, "faces": faces, "ms": ms});
    let volume = match &served {
        Err(e) => {
            row["declined"] = json!(e.to_string());
            None
        }
        Ok(body) => {
            let faults = body.validate_all();
            if !faults.is_empty() {
                row["invalid"] = json!(format!("{faults:?}"));
            }
            Some(body_volume(body)?)
        }
    };
    row["volume"] = json!(volume);
    let paths = ["a", "b"].map(|side| work.join(format!("{name}-{side}.step")));
    export(&a, &paths[0])?;
    export(&b, &paths[1])?;
    let other = opencascade(theirs, &[&paths[0], &paths[1]]).unwrap_or(Value::Null);
    let answer = (other["valid"] == true)
        .then(|| other["volume"].as_f64())
        .flatten();
    row["opencascade"] = other;
    row["verdict"] = json!(match (volume, answer) {
        (None, _) => "declined",
        _ if !row["invalid"].is_null() => "invalid",
        (Some(_), None) => "alone",
        (Some(v), Some(o)) if (v - o).abs() <= AGREES * smaller => "agree",
        _ => "differ",
    });
    if let (Ok(body), "differ" | "alone") = (&served, row["verdict"].as_str().unwrap_or("")) {
        row["witnesses"] = witnesses(op, (&a, &b), body, work, &name)?;
    }
    println!("{row}");
    Ok(())
}
