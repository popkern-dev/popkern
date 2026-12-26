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

fn opencascade(op: &str, a: &Path, b: &Path) -> Option<Value> {
    let python = PathBuf::from(std::env::var_os("HOME")?).join("venvs/ocp/bin/python");
    let tool = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/occ-oracle/occ_fuse.py");
    let out = std::process::Command::new(python)
        .arg(tool)
        .args(["--op", op])
        .args([a, b])
        .output()
        .ok()?;
    serde_json::from_slice(&out.stdout).ok()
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
    let other = opencascade(theirs, &paths[0], &paths[1]).unwrap_or(Value::Null);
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
    println!("{row}");
    Ok(())
}
