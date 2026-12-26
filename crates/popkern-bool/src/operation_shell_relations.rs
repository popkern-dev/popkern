//! Whether two bodies whose boundaries cross nowhere lie one way as
//! wholes: one inside the other, or apart.
//!
//! A boundary that crosses nothing is on one side of the other body only
//! where it hangs together, which is a shell at a time. A body of several
//! shells (parted lumps, a cavity) can lie several ways at once: one lump
//! inside the other body and the rest outside it, or a body's skin in the
//! other's material round its cavity. Read off the first faces' probes
//! alone, a common part lost the lump that lay inside (corpus FT-X3 3661).
//! Such bodies go to the selection, which keeps whole faces by region.

use std::collections::BTreeMap;

use popkern_core::geometry::Point3;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, ShellHandle};

use super::relation_probes::probe_faces;
use crate::error::PointClassification;

type Boxes = [(FaceHandle, Aabb)];

/// The faces of each shell bounding `body`'s material.
fn shells(body: &BRep) -> Vec<Vec<FaceHandle>> {
    let mut of: BTreeMap<ShellHandle, Vec<FaceHandle>> = BTreeMap::new();
    for face in body.faces.keys() {
        if let Some(shell) = body.face_back_shell(face) {
            of.entry(shell).or_default().push(face);
        }
    }
    let mut shells: Vec<_> = of.into_values().collect();
    for faces in &mut shells {
        faces.sort();
    }
    shells
}

/// The sides of `outer` the shells of a body lie on, as (inside, outside).
/// A shell whose probes settle nothing (all on `outer`'s boundary) says
/// neither.
fn sides(
    (inner, inner_boxes): (&BRep, &Boxes),
    shells: Vec<Vec<FaceHandle>>,
    (outer, outer_boxes): (&BRep, &Boxes),
    tolerance: &Tolerance,
) -> (bool, bool) {
    let (mut inside, mut outside) = (false, false);
    let whole = around(outer_boxes, |_| true);
    for faces in shells {
        let shell = around(inner_boxes, |f| faces.contains(f));
        let clear = match (&shell, &whole) {
            (Some(x), Some(y)) => !x.overlaps(y, tolerance.linear()),
            _ => false,
        };
        if clear {
            outside = true;
        } else {
            match probe_faces(inner, faces, outer, outer_boxes, tolerance).verdict() {
                Some(PointClassification::Inside) => inside = true,
                Some(PointClassification::Outside) => outside = true,
                Some(PointClassification::OnBoundary) | None => {}
            }
        }
        if inside && outside {
            break;
        }
    }
    (inside, outside)
}

/// The box round the boxes of the faces `of` admits.
fn around(boxes: &Boxes, of: impl Fn(&FaceHandle) -> bool) -> Option<Aabb> {
    boxes
        .iter()
        .filter(|(f, _)| of(f))
        .map(|(_, x)| x.clone())
        .reduce(|x, y| Aabb {
            min: Point3::new(
                x.min.x.min(y.min.x),
                x.min.y.min(y.min.y),
                x.min.z.min(y.min.z),
            ),
            max: Point3::new(
                x.max.x.max(y.max.x),
                x.max.y.max(y.max.y),
                x.max.z.max(y.max.z),
            ),
        })
}

/// Whether the shells of `a` and `b`, whose boundaries cross nowhere, lie
/// several ways: neither one body inside the other nor the two apart.
pub(super) fn lie_several_ways(
    (a, boxes_a): (&BRep, &Boxes),
    (b, boxes_b): (&BRep, &Boxes),
    tolerance: &Tolerance,
) -> bool {
    let (of_a, of_b) = (shells(a), shells(b));
    if of_a.len() < 2 && of_b.len() < 2 {
        return false;
    }
    let (a_in, a_out) = sides((a, boxes_a), of_a, (b, boxes_b), tolerance);
    if a_in && a_out {
        return true;
    }
    let (b_in, b_out) = sides((b, boxes_b), of_b, (a, boxes_a), tolerance);
    // A skin each inside the other: one lies in the other's material and
    // holds its cavity.
    (b_in && b_out) || (a_in && b_in)
}

#[cfg(test)]
#[path = "operation_shell_relations_tests.rs"]
mod tests;
