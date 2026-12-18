//! Screw heads and the drives they carry (PK-1416): hex, socket,
//! countersunk, pan and button heads, each with its standard drive, no
//! drive, or any drive the [`crate::drive`] module cuts.
//!
//! The recess is cut into the head before the shank joins it, and the
//! shank's top end sits in the middle of the web under the recess floor
//! (as the socket head's always has: a shank reaching higher refilled
//! the recess, PK-671). A head too thin for the recess declines.
//!
//! Standard drives: socket heads their ISO 4762 hex socket (built as
//! before), countersunk heads the ISO 10642 hex socket, pan heads the
//! ISO 14583 hexalobular socket at its depth, button heads the
//! ISO 7380-1 hex socket; a hex head has none. A size those tables do not
//! hold declines a standard drive rather than invent one.
//!
//! The pan head is its cylinder under a sphere of the table's top
//! radius. ISO 7380-1 gives a button head's diameter and height but not
//! its dome: it is drawn as a sphere through the head's top and the rim
//! of a cylindrical band a sixth of the head's height (an
//! approximation, stated). The spheres' poles are turned off the axis
//! and outside the head, so no recess meets a pole.

use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_sketch::ProfileShape;

use crate::FastenerError;
use crate::builders::{self, hex_corner_ring, hexagon};
use crate::builders_shank::headed_screw;
use crate::drive::{DriveRecessOptions, DriveSpec, DriveStyle, drive_recess};
use crate::engine::{extrude_shape, intersect, revolved_tool};
use crate::spec::ThreadSpec;
use crate::standards_heads::{BUTTON_HEAD, COUNTERSUNK_SOCKET, PAN_HEAD, row};

/// A screw head's shape.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HeadStyle {
    /// Hex head (ISO 4017 proportions).
    Hex,
    /// Socket cap head (ISO 4762).
    Socket,
    /// 90° countersunk head (ISO 10642).
    Countersunk,
    /// Pan head (ISO 14583).
    Pan,
    /// Button head (ISO 7380-1).
    Button,
}

/// The drive a head carries.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HeadDrive {
    /// The head's standard drive (see the module docs).
    Standard,
    /// No drive.
    Plain,
    /// A recess of `drive`, its deepest point `depth` below the head's
    /// top (`None`: the drive's usual depth).
    Recess {
        /// The drive.
        drive: DriveSpec,
        /// Depth of the deepest point.
        depth: Option<f64>,
    },
}

/// A headed screw.
#[derive(Debug, Clone, PartialEq)]
pub struct ScrewParams {
    /// The thread.
    pub spec: ThreadSpec,
    /// Under-head length (overall for a countersunk head).
    pub length: f64,
    /// Thread only the last `thread_length` of the shank.
    pub thread_length: Option<f64>,
    /// The head.
    pub head: HeadStyle,
    /// Its drive.
    pub drive: HeadDrive,
    /// 45° tip lead-in chamfer.
    pub tip_chamfer: bool,
    /// Cosmetic thread: a plain root-diameter cylinder, no helix.
    pub cosmetic_thread: bool,
}

/// A head before its recess: the solid, the z of its top (the drive's
/// surface) and of its bottom, where the shank should end inside it
/// without a recess, and the z clear of the head for the thread.
struct Blank {
    body: BRep,
    top: f64,
    bottom: f64,
    overlap: f64,
    clear_z: f64,
}

/// Build a headed screw: head along −z above z = 0 (a countersunk
/// head's top at z = 0), shank along +z.
///
/// # Errors
///
/// [`FastenerError::InvalidSpec`] for a size no table holds when a
/// standard drive or a pan or button head needs one, or a recess deeper
/// than the head; drive and kernel errors as [`crate::drive::drive_recess`]
/// and [`builders::threaded_rod`].
pub fn screw(params: &ScrewParams, tolerance: Tolerance) -> Result<BRep, FastenerError> {
    popkern_core::kept_report!({
        params.spec.validate()?;
        positive("length", params.length)?;
        let spec = &params.spec;
        // The socket head's standard drive is its own socket, built as
        // before so documents keep their geometry.
        if (params.head, params.drive) == (HeadStyle::Socket, HeadDrive::Standard) {
            return builders::socket_cap_screw(
                &builders::SocketCapParams {
                    spec: spec.clone(),
                    length: params.length,
                    thread_length: params.thread_length,
                    tip_chamfer: params.tip_chamfer,
                    cosmetic_thread: params.cosmetic_thread,
                },
                tolerance,
            );
        }
        let blank = blank(params, tolerance)?;
        let (head, overlap) = match recess(spec, params.head, params.drive)? {
            None => (blank.body, blank.overlap),
            Some((drive, depth)) => {
                positive("drive depth", depth)?;
                if blank.top + depth >= blank.bottom {
                    return Err(FastenerError::InvalidSpec {
                        field: "drive depth",
                        value: depth,
                        requirement: "less than the head is thick, leaving a web under the recess",
                    });
                }
                let options = DriveRecessOptions {
                    depth: Some(depth),
                    clearance: 0.0,
                    angle: 0.0,
                };
                let top = Point3::new(0.0, 0.0, blank.top);
                let direction = Vec3::new(0.0, 0.0, 1.0);
                let cut = drive_recess(
                    &blank.body,
                    &drive,
                    top,
                    direction,
                    &options,
                    tolerance,
                    None,
                )?;
                (cut, 0.5 * (blank.top + depth + blank.bottom))
            }
        };
        headed_screw(
            head,
            spec,
            params.length,
            params.thread_length,
            overlap,
            blank.clear_z,
            params.tip_chamfer,
            params.cosmetic_thread,
            tolerance,
        )
    })
}

/// The drive `head` takes for `drive`, with its depth: `None` for none.
fn recess(
    spec: &ThreadSpec,
    head: HeadStyle,
    drive: HeadDrive,
) -> Result<Option<(DriveSpec, f64)>, FastenerError> {
    let mm = spec.millimetre();
    let d = spec.major_diameter() / mm;
    let hex = |s: f64| DriveSpec::new(DriveStyle::Hex, s * mm).with_millimetre(mm);
    let usual = |drive: DriveSpec| Some((drive, drive.usual_depth()));
    match (drive, head) {
        (HeadDrive::Plain, _) | (HeadDrive::Standard, HeadStyle::Hex) => Ok(None),
        (HeadDrive::Recess { drive, depth }, _) => {
            Ok(Some((drive, depth.unwrap_or_else(|| drive.usual_depth()))))
        }
        (HeadDrive::Standard, HeadStyle::Socket) => {
            Ok(usual(hex(spec.iso_socket_head().socket_across_flats / mm)))
        }
        (HeadDrive::Standard, HeadStyle::Countersunk) => {
            let (_, s) = row(COUNTERSUNK_SOCKET, d, |r| r.0).ok_or(untabulated(
                d,
                "a size ISO 10642 gives a socket for (M3 to M16), or a drive",
            ))?;
            Ok(usual(hex(s)))
        }
        (HeadDrive::Standard, HeadStyle::Button) => {
            let (_, _, _, s) = row(BUTTON_HEAD, d, |r| r.0)
                .ok_or(untabulated(d, "a size ISO 7380-1 tabulates (M3 to M12)"))?;
            Ok(usual(hex(s)))
        }
        (HeadDrive::Standard, HeadStyle::Pan) => {
            let (_, _, _, _, t, depth) = pan_row(d)?;
            let torx = DriveSpec::parse(&format!("T{t}"))?;
            let drive = DriveSpec {
                size: torx.size / torx.millimetre * mm,
                width: torx.width.map(|w| w / torx.millimetre * mm),
                millimetre: mm,
                ..torx
            };
            Ok(Some((drive, depth * mm)))
        }
    }
}

fn untabulated(d: f64, requirement: &'static str) -> FastenerError {
    FastenerError::InvalidSpec {
        field: "major_diameter",
        value: d,
        requirement,
    }
}

fn pan_row(d: f64) -> Result<(f64, f64, f64, f64, u32, f64), FastenerError> {
    row(PAN_HEAD, d, |r| r.0).ok_or(untabulated(
        d,
        "a size ISO 14583 tabulates for pan heads (M2 to M10)",
    ))
}

fn blank(params: &ScrewParams, tolerance: Tolerance) -> Result<Blank, FastenerError> {
    let spec = &params.spec;
    let mm = spec.millimetre();
    let d = spec.major_diameter() / mm;
    let level = |body: BRep, k: f64| Blank {
        body,
        top: -k,
        bottom: 0.0,
        overlap: -0.5 * k,
        clear_z: 0.0,
    };
    match params.head {
        HeadStyle::Hex => {
            let dims = spec.iso_hex_head();
            let (s, k) = (dims.across_flats, dims.height);
            let head = extrude_shape(hexagon(s), -k, k, "hex head", tolerance)?;
            let ring = hex_corner_ring(s, -k, -1.0, tolerance)?;
            Ok(level(
                crate::engine::subtract(&head, &ring, "hex head chamfer", tolerance)?,
                k,
            ))
        }
        HeadStyle::Socket => {
            let dims = spec.iso_socket_head();
            let k = dims.height;
            let circle = ProfileShape::Circle {
                radius: dims.diameter / 2.0,
            };
            Ok(level(
                extrude_shape(circle, -k, k, "socket head", tolerance)?,
                k,
            ))
        }
        HeadStyle::Countersunk => countersunk_blank(params, tolerance),
        HeadStyle::Pan => {
            let (_, dk, k, rf, _, _) = pan_row(d)?;
            let head = domed(dk * mm / 2.0, k * mm, rf * mm, "pan head", tolerance)?;
            Ok(level(head, k * mm))
        }
        HeadStyle::Button => {
            let (_, dk, k, _) = row(BUTTON_HEAD, d, |r| r.0)
                .ok_or(untabulated(d, "a size ISO 7380-1 tabulates (M3 to M12)"))?;
            let (a, k) = (dk * mm / 2.0, k * mm);
            // The dome over a band a sixth of the head's height: a sphere
            // through the top and the band's rim.
            let cap = k * 5.0 / 6.0;
            let r = (a * a + cap * cap) / (2.0 * cap);
            Ok(level(domed(a, k, r, "button head", tolerance)?, k))
        }
    }
}

fn countersunk_blank(params: &ScrewParams, tolerance: Tolerance) -> Result<Blank, FastenerError> {
    let spec = &params.spec;
    let r_head = spec.iso_countersunk_head_diameter() / 2.0;
    let r_shank = spec.major_diameter() / 2.0;
    let head_depth = r_head - r_shank;
    if params.length <= head_depth + spec.lead() {
        return Err(FastenerError::InvalidSpec {
            field: "length",
            value: params.length,
            requirement: "longer than the head depth plus one thread lead",
        });
    }
    let profile = [
        (0.0, 0.0),
        (r_head, 0.0),
        (r_shank, head_depth),
        (0.0, head_depth),
    ];
    Ok(Blank {
        body: revolved_tool(&profile, "countersunk head", tolerance)?,
        top: 0.0,
        bottom: head_depth,
        overlap: head_depth / 2.0,
        clear_z: head_depth,
    })
}

/// A cylinder of `radius` from z = −`k` to 0 under a sphere of radius
/// `dome` through its top centre; the sphere's poles lie on the x axis
/// through its centre, `dome` out, past the cylinder.
fn domed(
    radius: f64,
    k: f64,
    dome: f64,
    stage: &str,
    tolerance: Tolerance,
) -> Result<BRep, FastenerError> {
    let construction = |e: popkern_core::error::CoreError| FastenerError::Construction {
        stage: stage.to_string(),
        detail: e.to_string(),
    };
    if dome <= radius {
        return Err(FastenerError::InvalidSpec {
            field: "dome radius",
            value: dome,
            requirement: "wider than the head",
        });
    }
    let cylinder = extrude_shape(ProfileShape::Circle { radius }, -k, k, stage, tolerance)?;
    let place = Transform3::translation(0.0, 0.0, dome - k)
        .compose(&Transform3::rotation_y(std::f64::consts::FRAC_PI_2));
    let sphere = BRep::sphere(dome, tolerance)
        .map_err(construction)?
        .transform(&place)
        .map_err(construction)?;
    intersect(&cylinder, &sphere, stage, tolerance)
}

fn positive(field: &'static str, value: f64) -> Result<(), FastenerError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(FastenerError::InvalidSpec {
            field,
            value,
            requirement: "finite and > 0",
        })
    }
}

#[cfg(test)]
#[path = "heads_tests.rs"]
mod tests;
