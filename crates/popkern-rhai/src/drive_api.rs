//! `drive_recess` on a body (PK-1414): a screwdriver's recess, cut into
//! any surface.
//!
//! The place is an axis (`axis_at(origin, direction)`, the direction
//! pointing into the material) or a face query; the drive a designation
//! (`"PH2"`, `"T25"`, millimetre sizes) or a map `#{ style, size }` in
//! model units.

use popkern_fastener::{DriveSpec, DriveStyle};
use popkern_history::unit::Unit;
use popkern_script::FaceSelector;
use popkern_script::body_drive::{DriveArg, DrivePlacement, DriveRecessArgs};
use popkern_script::scalar::Scalar;
use rhai::{Dynamic, Engine, EvalAltResult};

use crate::args::{self, Options};
use crate::body_api::ScriptBody;
use crate::error::{IntoScriptResult, argument_error};
use crate::fastener_api::per_millimetre;
use crate::profile_api::ScriptAxis;

const OPTIONS: &[&str] = &["label", "at", "depth", "clearance", "angle"];

/// A drive from a designation or a `#{ style, size, width?, pin? }` map.
pub(crate) fn drive(value: &Dynamic, unit: Unit) -> Result<DriveArg, Box<EvalAltResult>> {
    if let Ok(text) = value.clone().into_string() {
        let spec = DriveSpec::parse(&text).map_err(|e| argument_error("drive", e.to_string()))?;
        let scale = per_millimetre(unit);
        return Ok(DriveArg {
            style: spec.style,
            size: Scalar::Literal(spec.size * scale),
            width: spec.width.map(|w| Scalar::Literal(w * scale)),
            pin: spec.pin,
        });
    }
    let Some(map) = value.read_lock::<rhai::Map>() else {
        return Err(argument_error(
            "drive",
            "a drive is a designation ('PH2', 'PZ2', 'T25', 'TR25', 'H5', 'SQ2', 'SL5.5', \
             'TA20', 'P5') or a #{ style, size } map",
        ));
    };
    if let Some(key) = map
        .keys()
        .find(|k| !matches!(k.as_str(), "style" | "size" | "width" | "pin"))
    {
        return Err(argument_error(
            "drive",
            format!("a drive map takes 'style', 'size', 'width' and 'pin' (got '{key}')"),
        ));
    }
    let spellings = DriveStyle::ALL.map(|s| (s.spelling(), s));
    let style = match map.get("style") {
        Some(v) => args::spelling("style", v, &spellings)?,
        None => {
            return Err(argument_error("drive", "a drive map needs a 'style'"));
        }
    };
    let size = match map.get("size") {
        Some(v) => args::scalar("size", v)?,
        None => {
            return Err(argument_error(
                "drive",
                format!(
                    "a {} drive needs a 'size': its {}",
                    style.spelling(),
                    style.size_meaning()
                ),
            ));
        }
    };
    Ok(DriveArg {
        style,
        size,
        width: map
            .get("width")
            .map(|v| args::scalar("width", v))
            .transpose()?,
        pin: map
            .get("pin")
            .map(|v| args::boolean("pin", v))
            .transpose()?
            .unwrap_or(false),
    })
}

enum Place {
    Axis(ScriptAxis),
    Face(FaceSelector),
}

fn drive_recess(
    sb: &mut ScriptBody,
    place: Place,
    spec: &Dynamic,
    options: &Dynamic,
) -> Result<ScriptBody, Box<EvalAltResult>> {
    let options = Options::parse("drive_recess", options, OPTIONS)?;
    let unit = sb.model.borrow_mut().length_unit();
    let drive = drive(spec, unit)?;
    let at = options.with("at", args::vec3)?;
    let placement = match (place, at) {
        (Place::Face(face), at) => DrivePlacement::Face { face, at },
        (Place::Axis(axis), None) => DrivePlacement::Axis(axis.spec()),
        (Place::Axis(_), Some(_)) => {
            return Err(argument_error(
                "at",
                "an axis already says where the recess goes; 'at' picks a point on a face",
            ));
        }
    };
    let recess = DriveRecessArgs {
        depth: options.with("depth", args::scalar)?,
        clearance: options.with("clearance", args::scalar)?,
        angle: options.with("angle", args::scalar)?,
    };
    let model = sb.model.clone();
    let body = sb
        .body
        .drive_recess(
            &mut model.borrow_mut(),
            placement,
            drive,
            recess,
            &options.label()?,
        )
        .script()?;
    Ok(ScriptBody::new(model, body))
}

/// Register `drive_recess`.
pub fn register(engine: &mut Engine) {
    engine
        .register_fn(
            "drive_recess",
            |b: &mut ScriptBody, axis: ScriptAxis, drive: Dynamic| {
                drive_recess(b, Place::Axis(axis), &drive, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "drive_recess",
            |b: &mut ScriptBody, axis: ScriptAxis, drive: Dynamic, o: Dynamic| {
                drive_recess(b, Place::Axis(axis), &drive, &o)
            },
        )
        .register_fn(
            "drive_recess",
            |b: &mut ScriptBody, face: FaceSelector, drive: Dynamic| {
                drive_recess(b, Place::Face(face), &drive, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "drive_recess",
            |b: &mut ScriptBody, face: FaceSelector, drive: Dynamic, o: Dynamic| {
                drive_recess(b, Place::Face(face), &drive, &o)
            },
        );
}
