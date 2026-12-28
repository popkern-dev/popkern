//! Contact discovery in the face-pair pass (W3a/W3b, tangency design
//! §4.8): each unique surface pair the pass solves, unless its windows
//! are proved apart, is searched for contacts over the same windows
//! (a pair crossing in a curve can touch elsewhere too). A touch
//! within the linear reach lying on both trimmed faces is a
//! [`FaceContact`], the vertex table's `SourceKind::Contact` candidate.
//! With the shadow log set, one `ContactDiscovery` line per boolean
//! counts the pairs searched, the contacts, those kept, and the typed
//! solve's time (curves and contacts together).

use popkern_core::geometry::Point3;
use popkern_core::geometry::intersection::contact_classify::{ContactScale, SurfaceContactKind};
use popkern_core::geometry::intersection::contact_discovery::ContactSearch;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

use super::{FacePairTask, PairInputs};

/// Two operand faces touching at an isolated point, neither crossing the
/// other there: found by the face-pair pass where the pair meets in no
/// curve.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceContact {
    /// Operand A's face.
    pub face_a: FaceHandle,
    /// Operand B's face.
    pub face_b: FaceHandle,
    /// The touch, on A's face.
    pub point: Point3,
    /// Its parameters on A's face.
    pub uv_a: (f64, f64),
    /// Its parameters on B's face.
    pub uv_b: (f64, f64),
    /// The signed gap there (within the linear reach).
    pub gap: f64,
    /// Which side of A's surface (its evaluated normal) B's surface
    /// lies near the touch, as the contact classifier read it.
    pub side: Option<popkern_core::geometry::intersection::contact_classify::ContactSide>,
}

/// Two operand faces tangent at a point where branches of their
/// intersection cross: the records carry the branches, the expected
/// pinch of the result (`operation_tangent_pinch`) is read from this.
#[derive(Debug, Clone)]
pub(crate) struct FaceCrossing {
    /// Operand A's face.
    pub face_a: FaceHandle,
    /// Operand B's face.
    pub face_b: FaceHandle,
    /// The point, on A's face.
    pub point: Point3,
    /// Its parameters on A's face.
    pub uv_a: (f64, f64),
    /// Its parameters on B's face.
    pub uv_b: (f64, f64),
    /// The two branches' unit tangents.
    pub branches: [popkern_core::geometry::Vec3; 2],
}

/// What the pass found its faces touch at where they meet in no curve:
/// isolated touches, tangent curves, and the points within the reach on
/// both faces the classifier left undecided (each with its reason),
/// which the intersection stage declines where no record carries them
/// (`contact_undecided`); and where they are tangent and cross.
pub(crate) type PassContacts = (
    Vec<FaceContact>,
    Vec<popkern_core::geometry::curve::CurveOnEdge>,
    Vec<(
        FaceContact,
        popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason,
    )>,
    Vec<FaceCrossing>,
);

/// The faces' size: the larger window's size in space
/// (`touch_ring::window_extent`, the one measure).
pub(super) fn extent(inp: &PairInputs<'_>, tolerance: &Tolerance) -> f64 {
    use popkern_core::geometry::intersection::touch_ring::window_extent;
    window_extent(inp.surf_a, inp.r1)
        .max(window_extent(inp.surf_b, inp.r2))
        .max(tolerance.linear())
}

/// Whether the pair's NURBS face window is proved farther than the
/// linear reach from the other, analytic, surface: no touch to search
/// for (`self_contact::patches_clear`).
pub(super) fn proved_apart(inp: &PairInputs<'_>, tolerance: &Tolerance) -> bool {
    use crate::postprocess::self_contact::patches_clear::window_clear_of_surface;
    let pad = tolerance.linear_reach();
    match (inp.surf_a, inp.surf_b) {
        (SurfaceGeometry::Nurbs(n), other) if other.as_nurbs().is_none() => {
            window_clear_of_surface(n, &inp.r1, other, pad)
        }
        (other, SurfaceGeometry::Nurbs(n)) if other.as_nurbs().is_none() => {
            window_clear_of_surface(n, &inp.r2, other, pad)
        }
        (
            SurfaceGeometry::Cylinder {
                origin: o1,
                axis: a1,
                radius: r1,
            },
            SurfaceGeometry::Cylinder {
                origin: o2,
                axis: a2,
                radius: r2,
            },
        ) => cylinders_cannot_touch((*o1, *a1, *r1), (*o2, *a2, *r2), pad),
        (SurfaceGeometry::Nurbs(_), _)
        | (_, SurfaceGeometry::Nurbs(_))
        | (
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_),
            _,
        )
        | (
            SurfaceGeometry::Cylinder { .. },
            SurfaceGeometry::Plane { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_),
        ) => false,
    }
}

/// Whether two cylinders cannot touch: a touch needs parallel normals,
/// which for skew axes point along their common perpendicular, and the
/// generators there meet only when the axes lie `r1 + r2` or `|r1 - r2|`
/// apart (within `pad`). Parallel axes touch along a line exactly when
/// their distance is one of those: a tangent curve, which the same
/// search finds for W3c (`ff_parallel_contact_curves`), so they are
/// apart only otherwise (YY-K 3052: two parallel rods touching along a
/// ruling were read apart, never searched, and the post-construction
/// search found the line).
fn cylinders_cannot_touch(
    (o1, a1, r1): (Point3, popkern_core::geometry::Vec3, f64),
    (o2, a2, r2): (Point3, popkern_core::geometry::Vec3, f64),
    pad: f64,
) -> bool {
    let (Some(a1), Some(a2)) = (a1.normalized(), a2.normalized()) else {
        return false;
    };
    let (r1, r2) = (r1.abs(), r2.abs());
    let delta = o2 - o1;
    let d = match a1.cross(&a2).normalized() {
        Some(n) => delta.dot(&n).abs(),
        // Parallel: the axes' distance in the cross-section.
        None => (delta - a1 * delta.dot(&a1)).length(),
    };
    (d - (r1 + r2)).abs() > pad && (d - (r1 - r2).abs()).abs() > pad
}

/// The touches of each task's faces: every unique pair not proved apart
/// was searched (`ContactSearchPolicy::Always`: a pair crossing in a
/// curve can touch elsewhere, where no record reaches), and each of its
/// tasks keeps the isolated touches within the linear reach lying on
/// both of its trimmed faces (a crossing's points are typed crossings,
/// never tangent points, so its records keep them).
/// Tangent curves are W3c's, never point candidates.
pub(super) fn discover(
    (tasks, unique_of_task): (&[FacePairTask], &[Option<usize>]),
    unique: &[&PairInputs<'_>],
    searches: &[Option<ContactSearch>],
    (a, b): (&BRep, &BRep),
    (tolerance, solve_ms): (&Tolerance, f64),
) -> PassContacts {
    let reach = tolerance.linear_reach();
    let mut out = Vec::new();
    let mut curves = Vec::new();
    let mut undecided = Vec::new();
    let mut crossings = Vec::new();
    for (task, ui) in tasks.iter().zip(unique_of_task) {
        let Some(Some(found)) = ui.map(|ui| &searches[ui]) else {
            continue;
        };
        let (Some(sa), Some(sb)) = (surface(a, task.face_a), surface(b, task.face_b)) else {
            continue;
        };
        if let Some(inp) = ui.map(|ui| unique[ui]) {
            curves.extend(super::ff_parallel_contact_curves::contact_curves(
                &found.contacts,
                (sa, inp.r1, a, task.face_a),
                (sb, inp.r2, b, task.face_b),
                ContactScale {
                    linear: tolerance.linear(),
                    extent: extent(inp, tolerance),
                },
                reach,
            ));
        }
        for c in &found.contacts {
            let on = |brep: &BRep, face: FaceHandle, s: &SurfaceGeometry, uv: (f64, f64)| {
                use popkern_core::geometry::surface::SurfaceEval as _;
                let p = s.point_at(uv.0, uv.1);
                brep.face_interior_holds(face, &p, reach)
                    || brep.point_near_face_boundary(face, &p, reach)
            };
            if c.gap.abs() > reach
                || !on(a, task.face_a, sa, c.uv1)
                || !on(b, task.face_b, sb, c.uv2)
            {
                continue;
            }
            let held = FaceContact {
                face_a: task.face_a,
                face_b: task.face_b,
                point: c.point,
                uv_a: c.uv1,
                uv_b: c.uv2,
                gap: c.gap,
                side: None,
            };
            match &c.classification.kind {
                SurfaceContactKind::TangentPoint { .. } => {}
                SurfaceContactKind::CrossingPoint { branches } => {
                    if let [p, q] = branches[..] {
                        crossings.push(FaceCrossing {
                            face_a: task.face_a,
                            face_b: task.face_b,
                            point: c.point,
                            uv_a: c.uv1,
                            uv_b: c.uv2,
                            branches: [p, q],
                        });
                    }
                    continue;
                }
                // Rings agreeing there is no crossing leave only which
                // kind of non-crossing contact it is undecided: a tangent
                // curve or a coincidence goes to its own path as those
                // classified so do (a flush slot closed at the tolerance,
                // `sub_tolerance_slot.rs`), never to a decline.
                SurfaceContactKind::Undecided { .. } if c.classification.no_crossing => continue,
                SurfaceContactKind::Undecided { reason } => {
                    undecided.push((held, *reason));
                    continue;
                }
                SurfaceContactKind::TangentCurve { .. } | SurfaceContactKind::Coincident => {
                    continue;
                }
            }
            out.push(FaceContact {
                face_a: task.face_a,
                face_b: task.face_b,
                point: c.point,
                uv_a: c.uv1,
                uv_b: c.uv2,
                gap: c.gap,
                side: match c.classification.kind {
                    SurfaceContactKind::TangentPoint { side } => Some(side),
                    SurfaceContactKind::CrossingPoint { .. }
                    | SurfaceContactKind::TangentCurve { .. }
                    | SurfaceContactKind::Coincident
                    | SurfaceContactKind::Undecided { .. } => None,
                },
            });
        }
    }
    if !unique.is_empty() {
        popkern_core::decision::emit(crate::decision::BoolDecision::ContactDiscovery {
            pairs: unique.len(),
            searched: searches.iter().flatten().count(),
            contacts: searches.iter().flatten().map(|s| s.contacts.len()).sum(),
            kept: out.len(),
            solve_ms,
        });
    }
    (out, curves, undecided, crossings)
}

fn surface(brep: &BRep, face: FaceHandle) -> Option<&SurfaceGeometry> {
    Some(&brep.faces.get(face)?.surface.as_ref()?.geometry)
}

#[cfg(test)]
mod tests {
    use super::cylinders_cannot_touch;
    use popkern_core::geometry::{Point3, Vec3};

    /// Parallel rods touching along a ruling, outside or inside, are not
    /// apart (recorded failing state: parallel axes were always apart);
    /// a rod a millimetre clear is.
    #[test]
    fn parallel_cylinders_touching_along_a_line_are_not_apart() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let pad = 1e-6 * (1.0 + 1e-6);
        let rod = |x: f64, r: f64| (Point3::new(x, 0.0, 3.0), z * 2.0, r);
        assert!(!cylinders_cannot_touch(rod(0.0, 1.0), rod(1.5, 0.5), pad));
        assert!(!cylinders_cannot_touch(rod(0.0, 1.0), rod(0.5, 0.5), pad));
        assert!(cylinders_cannot_touch(rod(0.0, 1.0), rod(1.501, 0.5), pad));
        assert!(cylinders_cannot_touch(rod(0.0, 1.0), rod(1.0, 0.5), pad));
    }
}
