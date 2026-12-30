//! Cavities nested once the result is complete: the one nesting authority
//! (PK-1293; corpus SS-X3).
//!
//! The cellular assembly splits its result's faces into edge-connected
//! components and makes each its own solid
//! ([`BRep::separate_pieces`]). It once nested them
//! there too, by ray parity before the faces' trims and orientation were
//! final: a sphere piece bounded by one circle takes its side from its
//! loop's winding, so mid-assembly a void cut from two crossing balls by a
//! third read Outside them and was wired as a second solid, its shell
//! enclosing negative volume; and a nested component that offered no
//! interior point declined the partition, serving two solids as one shell
//! (a ball through a cylinder's cap, minus the cylinder). Here, after the
//! output repairs, a solid region whose outer shell encloses negative
//! volume (the sign of the sampled volume, as the validator reads it) is
//! moved into the smallest other solid whose outer shell holds a point of
//! its void by the boolean's ray parity, and its region becomes the
//! hollow itself (`BRep::hollow_region_into`: left part of the outside,
//! the hollow was read as open space and its volume added to the solid's);
//! a solid standing in the hollow is moved into it. One nothing holds
//! stays for the validator to report. The
//! sampled winding and volume cannot decide it: they undercount sphere
//! pieces bounded by short arcs (a void of 0.66 read 0.50, its host of
//! 19.9 read 10.8, the host's winding 0.5 inside).

use popkern_core::answer::Answer;
use popkern_core::geometry::Point3;
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::topology::{BRep, FaceHandle, RegionHandle, RegionKind};

use crate::classify::point_in_solid;
use crate::error::{BoolError, PointClassification};

/// Sort the pieces of the finished `brep`, whatever regions its maker filed
/// them under, into solids: one for each lump, its cavities in it, a lump
/// standing in a cavity a solid of its own there.
///
/// # Errors
///
/// [`BoolError::MembershipUndecided`] where nothing says whether a solid
/// holds a cavity.
pub fn sort_into_solids(brep: &mut BRep) -> Result<(), BoolError> {
    if brep.separate_pieces() > 1 {
        nest_inverted_solid_shells(brep)?;
    }
    Ok(())
}

/// One solid region read by its outer shell.
struct SolidCell {
    region: RegionHandle,
    faces: Vec<FaceHandle>,
    volume: f64,
}

/// Nest every solid region whose outer shell encloses negative volume in
/// the smallest other solid holding its void. Returns how many moved.
///
/// # Errors
///
/// [`BoolError::MembershipUndecided`] where nothing says whether a solid
/// holds the void.
pub(crate) fn nest_inverted_solid_shells(brep: &mut BRep) -> Result<usize, BoolError> {
    // A cell nests only in another solid: with one solid region there is
    // no host, and its volume (sampled over every face, each sample
    // classified against all its loops) is not read. Reading it anyway
    // made a cut into a body of many holes cost with the body (a disc's
    // 64th slot 18x its first, PK-1329).
    let solids = brep
        .regions
        .iter()
        .filter(|&(r, data)| r != brep.outside && data.kind == RegionKind::Solid)
        .take(2)
        .count();
    if solids < 2 {
        return Ok(0);
    }
    let cells = solid_cells(brep);
    if !cells.iter().any(|c| c.volume < 0.0) {
        return Ok(0);
    }
    let boxes = crate::intersect::compute_face_aabbs(brep);
    let boxes_of = |faces: &[FaceHandle]| -> Vec<_> {
        boxes
            .iter()
            .filter(|(f, _)| faces.contains(f))
            .cloned()
            .collect()
    };
    let inside = |q: &Point3, faces: &[FaceHandle]| {
        point_in_solid(q, brep, &boxes_of(faces)).map(|c| c == PointClassification::Inside)
    };
    let mut moves: Vec<(&SolidCell, RegionHandle)> = Vec::new();
    for cell in cells.iter().filter(|c| c.volume < 0.0) {
        let Some(q) = void_point(brep, &cell.faces, &boxes_of(&cell.faces), &|q| {
            inside(q, &cell.faces) == Answer::Known(true)
        }) else {
            continue;
        };
        // A solid standing in the void may hold that point of it, but none
        // of the void's own boundary.
        let rim = crate::classify::pick_sample_point(brep, cell.faces[0]);
        let mut host: Option<&SolidCell> = None;
        for h in cells
            .iter()
            .filter(|h| h.volume > 0.0 && h.region != cell.region)
            .filter(|h| !h.faces.iter().any(|f| cell.faces.contains(f)))
        {
            let reaches = point_in_solid(&rim, brep, &boxes_of(&h.faces));
            if reaches == Answer::Known(PointClassification::Outside) {
                continue;
            }
            let holds = inside(&q, &h.faces)
                .or_decline(|reason| BoolError::MembershipUndecided { point: q, reason })?;
            if holds && host.is_none_or(|smallest| h.volume < smallest.volume) {
                host = Some(h);
            }
        }
        if let Some(h) = host {
            moves.push((cell, h.region));
        }
    }
    // The hollow each solid standing in one lies in: the smallest holding
    // a point of its boundary.
    let mut floats: Vec<(RegionHandle, RegionHandle)> = Vec::new();
    for body in cells.iter().filter(|c| c.volume > 0.0) {
        let Some(&face) = body.faces.first() else {
            continue;
        };
        let q = crate::classify::pick_sample_point(brep, face);
        let mut held: Option<&SolidCell> = None;
        for &(hollow, host) in &moves {
            if host == body.region {
                continue;
            }
            let holds = inside(&q, &hollow.faces)
                .or_decline(|reason| BoolError::MembershipUndecided { point: q, reason })?;
            if holds && held.is_none_or(|h| hollow.volume > h.volume) {
                held = Some(hollow);
            }
        }
        if let Some(hollow) = held {
            floats.push((body.region, hollow.region));
        }
    }
    let mut nested = 0;
    for (cell, host) in &moves {
        nested += usize::from(brep.hollow_region_into(cell.region, *host));
    }
    for (body, hollow) in floats {
        brep.float_region_in(body, hollow);
    }
    Ok(nested)
}

/// Every solid region with its outer shell's faces and the signed volume
/// they enclose.
fn solid_cells(brep: &BRep) -> Vec<SolidCell> {
    brep.regions
        .iter()
        .filter(|&(r, data)| r != brep.outside && data.kind == RegionKind::Solid)
        .filter_map(|(region, data)| {
            let shell = data.shell;
            let sides: Vec<(FaceHandle, f64)> = brep
                .faces
                .iter()
                .filter_map(|(h, f)| match (f.back == shell, f.front == shell) {
                    (true, false) => Some((h, 1.0)),
                    (false, true) => Some((h, -1.0)),
                    _ => None,
                })
                .collect();
            let volume = brep.enclosed_signed_volume(&sides)?;
            Some(SolidCell {
                region,
                faces: sides.iter().map(|s| s.0).collect(),
                volume,
            })
        })
        .collect()
}

/// A point of the void `faces` bound, read inside them by `inside`
/// (parity, blind to their orientation): marched from each face's sample
/// point along its normal, either way, in tenths of the faces' box.
fn void_point(
    brep: &BRep,
    faces: &[FaceHandle],
    boxes: &[(
        FaceHandle,
        popkern_core::geometry::intersection::surface_subdivision::Aabb,
    )],
    inside: &dyn Fn(&Point3) -> bool,
) -> Option<Point3> {
    let (lo, hi) = boxes
        .iter()
        .map(|(_, b)| (b.min, b.max))
        .reduce(|(a0, a1), (b0, b1)| {
            (
                Point3::new(a0.x.min(b0.x), a0.y.min(b0.y), a0.z.min(b0.z)),
                Point3::new(a1.x.max(b1.x), a1.y.max(b1.y), a1.z.max(b1.z)),
            )
        })?;
    let size = lo.distance_to(&hi);
    faces.iter().find_map(|&face| {
        let p = crate::classify::pick_sample_point(brep, face);
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        let (u, v) = surface.closest_point(&p)?;
        let n = surface.normal_at(u, v).normalized()?;
        [1.0, -1.0].into_iter().find_map(|sign| {
            (1..5)
                .map(|k| p + n * (sign * 0.1 * k as f64 * size))
                .find(|q| inside(q))
        })
    })
}

#[cfg(test)]
#[path = "cavity_nesting_tests.rs"]
mod tests;
