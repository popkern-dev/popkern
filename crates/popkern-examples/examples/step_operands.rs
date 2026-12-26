//! Write booleans of an imported STEP file's parts for `real_boolean`.
//!
//!     step_operands <file.step> <out dir>
//!
//! Each different valid solid is halved twice, by a block turned out of
//! the part's own directions and by one along them through the middle of
//! its box: the material kept (`Intersection`) and taken away
//! (`Subtraction`). Prints how many solids were read, and why one was
//! left out.

use std::collections::BTreeSet;
use std::path::PathBuf;

use popkern_core::geometry::transform::Transform3;
use popkern_core::topology::BRep;

type Failure = Box<dyn std::error::Error>;

/// A cube reaching well past `body`, one face through its box's middle.
fn half_space(body: &BRep, turn: &Transform3) -> Result<BRep, Failure> {
    let around = body.extent_box().ok_or("a body with no extent")?;
    let side = 4.0 * around.min.distance_to(&around.max);
    let [x, y, z] = [
        0.5 * (around.min.x + around.max.x),
        0.5 * (around.min.y + around.max.y),
        0.5 * (around.min.z + around.max.z),
    ];
    let place = Transform3::translation(x, y, z)
        .compose(turn)
        .compose(&Transform3::translation(-0.5 * side, -0.5 * side, 0.0))
        .compose(&Transform3::scale_uniform(side));
    Ok(BRep::unit_cube()?.transform(&place)?)
}

fn main() -> Result<(), Failure> {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [file, out] = args.as_slice() else {
        return Err("usage: step_operands <file.step> <out dir>".into());
    };
    std::fs::create_dir_all(out)?;
    let read = popkern_io::import_step_file(file, &popkern_io::StepImportOptions::default())?;
    for entry in read.diagnostics.entries() {
        if entry.message.contains("kept without") {
            println!("{}", entry.message);
        }
    }
    let turned = Transform3::rotation_z(0.7).compose(&Transform3::rotation_x(1.1));
    let mut seen = BTreeSet::new();
    let shapes = read.document.products.iter().flat_map(|p| &p.shapes);
    for (index, solid) in shapes.flat_map(|s| &s.solids).enumerate() {
        let text = serde_json::to_string(solid)?;
        if !seen.insert(text) {
            continue;
        }
        if let Some(fault) = solid.validate_all().first() {
            println!("solid {index} left out: {fault}");
            continue;
        }
        if solid.faces.is_empty() {
            println!("solid {index} left out: no faces");
            continue;
        }
        for (how, turn) in [("turned", &turned), ("along", &Transform3::identity())] {
            let tool = half_space(solid, turn).map_err(|e| {
                let faces = solid.faces.len();
                format!("solid {index}, {faces} faces: {e}")
            })?;
            for op in ["Subtraction", "Intersection"] {
                let row = serde_json::json!({ "op": op, "a": solid, "b": tool });
                std::fs::write(
                    out.join(format!("s{index}-{how}-{op}.json")),
                    row.to_string(),
                )?;
            }
        }
    }
    println!("{} different solids", seen.len());
    Ok(())
}
