//! Round-trip emit for the screw drive recess (PK-1414). The drive emits
//! as its `#{ style, size }` map, the recorded parameters.

use popkern_history::FeatureTree;
use popkern_history::feature_drive::{DrivePlacementDesc, DriveRecessDesc};
use popkern_history::unit::Unit;

use super::{axis, label_option, options};
use crate::emit::EmitError;
use crate::emit_spelling::{Speller, quoted, scalar, vec3};

/// The body-chained `.drive_recess(..)` call.
pub(super) fn drive_call(
    tree: &FeatureTree,
    unit: Unit,
    context: &str,
    label: &str,
    spell: Speller<'_>,
    desc: &DriveRecessDesc,
) -> Result<String, EmitError> {
    let mut drive = format!(
        "#{{ style: {}, size: {}",
        quoted(desc.style.spelling()),
        scalar(tree, desc.size, context)?
    );
    if let Some(id) = desc.width {
        drive.push_str(&format!(", width: {}", scalar(tree, id, context)?));
    }
    if desc.pin {
        drive.push_str(", pin: true");
    }
    drive.push_str(" }");
    let mut pairs = Vec::new();
    let place = match &desc.placement {
        DrivePlacementDesc::Axis(a) => axis(spell, a, unit)?,
        DrivePlacementDesc::Face { face, at } => {
            if let Some(at) = at {
                pairs.push((
                    "at",
                    vec3(at.map(|c| crate::emit_spelling::display_value(unit, c))),
                ));
            }
            spell("face", std::slice::from_ref(face), true)?
        }
    };
    if let Some(id) = desc.depth {
        pairs.push(("depth", scalar(tree, id, context)?));
    }
    for (key, id) in [("clearance", desc.clearance), ("angle", desc.angle)] {
        let value = scalar(tree, id, context)?;
        if value != "0" && value != "0.0" {
            pairs.push((key, value));
        }
    }
    pairs.push(label_option(label));
    Ok(format!(".drive_recess({place}, {drive}{})", options(pairs)))
}
