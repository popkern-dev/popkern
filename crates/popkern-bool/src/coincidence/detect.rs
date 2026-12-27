//! Which faces of the bodies are one place, decided once for all of them
//! before any pair is solved.
//!
//! Whether two faces are is [`popkern_core::geometry::same_place`]'s to say.
//! Here every pair whose boxes meet is asked, and the pairs that are one
//! place are held to groups with a leader ([`super::groups`]).

use std::cell::OnceCell;

use popkern_core::answer::{Answer, UndecidedReason};
use popkern_core::decision::emit;
use popkern_core::geometry::Point3;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::geometry::same_place::{Lie, SamePlaceRung};
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::same_place::FaceArea;
use popkern_core::topology::{BRep, FaceHandle};

use super::classify::classify_face_orientation;
use super::groups::{Link, cut_links};
use super::types::{CoincidenceMap, CoincidenceOrientation, FaceOverlap};
use crate::decision::BoolDecision;

/// A body's faces and their boxes.
type Boxes = [(FaceHandle, Aabb)];

/// How two faces lie when one has no boundary to read its side at.
const NO_BOUNDARY: Answer<CoincidenceOrientation> = Answer::Undecided(UndecidedReason::SidesAlike);

/// The faces of `a` and `b` that are one place.
pub(crate) fn detect_coincidences(
    a: &BRep,
    b: &BRep,
    aabbs_a: &Boxes,
    aabbs_b: &Boxes,
    tolerance: &Tolerance,
) -> CoincidenceMap {
    among(&[(a, aabbs_a), (b, aabbs_b)], tolerance)
        .pop()
        .unwrap_or_default()
}

/// A face of the list, its area read when it is first asked about.
struct Asked<'a> {
    body: usize,
    face: FaceHandle,
    reach_box: &'a Aabb,
    area: OnceCell<Option<FaceArea<'a>>>,
}

/// A pair of faces that are one place.
struct Same {
    link: Link,
    found: SamePlaceRung,
}

/// The faces of `bodies` that are one place, for every two of them: the
/// first with the second, the first with the third and so on.
pub(crate) fn among(bodies: &[(&BRep, &Boxes)], tolerance: &Tolerance) -> Vec<CoincidenceMap> {
    let reach = tolerance.linear_reach();
    let mut faces: Vec<Asked<'_>> = Vec::new();
    let mut starts = Vec::new();
    for (body, (_, boxes)) in bodies.iter().enumerate() {
        starts.push(faces.len());
        faces.extend(boxes.iter().map(|(face, reach_box)| Asked {
            body,
            face: *face,
            reach_box,
            area: OnceCell::new(),
        }));
    }
    starts.push(faces.len());
    let asked = enabled(Mechanism::SamePlaces);
    let lie = |i: usize, j: usize| {
        if !asked {
            return None;
        }
        let area = |k: usize| {
            let f = &faces[k];
            f.area
                .get_or_init(|| FaceArea::boxed(bodies[f.body].0, f.face, f.reach_box.clone()))
                .as_ref()
        };
        Some(area(i)?.lies_with(area(j)?, reach))
    };
    let mut same: Vec<Same> = Vec::new();
    for x in 0..bodies.len() {
        for y in x + 1..bodies.len() {
            for i in starts[x]..starts[x + 1] {
                for j in starts[y]..starts[y + 1] {
                    if !faces[i].reach_box.overlaps(faces[j].reach_box, reach) {
                        continue;
                    }
                    let Some(placed) = lie(i, j) else {
                        continue;
                    };
                    match placed.lie {
                        Lie::Same { widest } => same.push(Same {
                            link: Link {
                                faces: (i, j),
                                gap: widest,
                                at: middle(faces[i].reach_box, faces[j].reach_box),
                            },
                            found: placed.found,
                        }),
                        Lie::OverPart { within, beyond } => emit(BoolDecision::SamePlaceInPart {
                            faces: (faces[i].face, faces[j].face),
                            within,
                            beyond,
                        }),
                        Lie::Apart { .. } | Lie::NothingShared => {}
                    }
                }
            }
        }
    }
    let links: Vec<Link> = same.iter().map(|s| s.link).collect();
    let cut = cut_links(&links, reach, |i, j| {
        lie(i, j).is_some_and(|p| match p.lie {
            Lie::Apart { .. } | Lie::OverPart { .. } => true,
            Lie::Same { .. } | Lie::NothingShared => false,
        })
    });
    for &k in &cut {
        let (i, j) = links[k].faces;
        emit(BoolDecision::SamePlaceCut {
            faces: (faces[i].face, faces[j].face),
            gap: links[k].gap,
        });
    }
    let mut out = Vec::new();
    for x in 0..bodies.len() {
        for y in x + 1..bodies.len() {
            let ((a, boxes_a), (b, boxes_b)) = (bodies[x], bodies[y]);
            let mut map = CoincidenceMap::default();
            for (k, s) in same.iter().enumerate() {
                let (i, j) = s.link.faces;
                if (faces[i].body, faces[j].body) != (x, y) || cut.contains(&k) {
                    continue;
                }
                let (face_a, face_b) = (faces[i].face, faces[j].face);
                let orientation =
                    classify_face_orientation(a, face_a, boxes_a, b, face_b, boxes_b, tolerance)
                        .unwrap_or(NO_BOUNDARY);
                if popkern_core::trace::trace_enabled("boolean") {
                    eprintln!(
                        "  [coincidence] A:{face_a:?} B:{face_b:?} -> {orientation:?} gap {:.1e} {:?}",
                        s.link.gap, s.found
                    );
                }
                map.face_overlaps.push(FaceOverlap {
                    face_a,
                    face_b,
                    orientation,
                    gap: s.link.gap,
                    found: s.found,
                });
            }
            out.push(map);
        }
    }
    out
}

/// The middle of where two boxes meet.
fn middle(a: &Aabb, b: &Aabb) -> Point3 {
    let mid = |a0: f64, a1: f64, b0: f64, b1: f64| 0.5 * (a0.max(b0) + a1.min(b1));
    Point3::new(
        mid(a.min.x, a.max.x, b.min.x, b.max.x),
        mid(a.min.y, a.max.y, b.min.y, b.max.y),
        mid(a.min.z, a.max.z, b.min.z, b.max.z),
    )
}
