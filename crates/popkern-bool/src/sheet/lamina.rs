//! One sheet form for the cell complex (PK-978, design §2): a face
//! holding both half-edges of each boundary edge, the outer loop and
//! the same edges reversed as an inner loop (`BodyKind::Sheet`).
//!
//! The core's sheet constructors build the other form, a front face
//! and a surfaceless backside face sharing the boundary edges (a closed
//! shell that reads as `BodyKind::Solid`). The backside face's loop
//! already traverses the boundary reversed: moved onto the front face
//! as an inner loop, it is the single-face form. Pcurves follow on
//! planar fronts; a curved front keeps its own and the moved half-edges
//! take theirs from the front's twins.

use popkern_core::geometry::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::RadialLinks;
use popkern_core::topology::same_place::FaceArea;
use popkern_core::topology::{BRep, FaceHandle};

/// Whether faces `a` and `b` lie on one plane facing opposite ways.
fn back_to_back(body: &BRep, a: FaceHandle, b: FaceHandle) -> bool {
    let normal = |f: FaceHandle| {
        let s = body.faces.get(f)?.surface.as_ref()?;
        match s.geometry {
            SurfaceGeometry::Plane { normal, .. } => {
                Some(normal * if s.orientation { 1.0 } else { -1.0 })
            }
            SurfaceGeometry::Cylinder { .. }
            | SurfaceGeometry::Cone { .. }
            | SurfaceGeometry::Sphere { .. }
            | SurfaceGeometry::Torus { .. }
            | SurfaceGeometry::Nurbs(_)
            | SurfaceGeometry::Gregory(_)
            | SurfaceGeometry::PolyhedralSpline(_) => None,
        }
    };
    let (Some(na), Some(nb)) = (normal(a), normal(b)) else {
        return false;
    };
    let (Some(x), Some(y)) = (FaceArea::of(body, a), FaceArea::of(body, b)) else {
        return false;
    };
    na.dot(&nb) < 0.0
        && x.continues(&y, Tolerance::default().linear_reach())
            .same()
            .is_some()
}

/// `body` in the single-face sheet form, when it is the two-face form:
/// every shell a pair of faces, exactly one with a surface, sharing all
/// their edges. `None` for any other body (a solid, or already a
/// sheet).
pub fn single_face_sheet(body: &BRep) -> Option<BRep> {
    popkern_core::kept_report!({
        let mut out = body.clone();
        let pairs: Vec<(FaceHandle, FaceHandle)> = out
            .back_shells()
            .into_iter()
            .map(|shell| {
                let faces = out.shell_faces(shell);
                let [a, b] = faces[..] else {
                    return None;
                };
                match (&out.faces[a].surface, &out.faces[b].surface) {
                    (Some(_), None) => Some((a, b)),
                    (None, Some(_)) => Some((b, a)),
                    // Both carry the plane, facing opposite ways: the front
                    // is the face the constructor made first.
                    (Some(_), Some(_)) if back_to_back(&out, a, b) => Some((a.min(b), a.max(b))),
                    _ => None,
                }
            })
            .collect::<Option<_>>()?;
        if pairs.is_empty() {
            return None;
        }
        for (front, back) in pairs {
            let back_face = out.faces.get(back)?;
            if !back_face.inner_loops.is_empty() {
                return None;
            }
            let ring = back_face.outer_loop;
            // Every edge of the backside must be shared with the front.
            let start = out.loops.get(ring)?.half_edge;
            let mut cursor = start;
            let mut moved = Vec::new();
            for _ in 0..=out.half_edges.len() {
                let he = out.half_edges.get(cursor)?;
                let twin_face = out
                    .loops
                    .get(he.mate().and_then(|m| out.half_edges.get(m))?.loop_)?
                    .face;
                if twin_face != front {
                    return None;
                }
                moved.push(cursor);
                cursor = he.next;
                if cursor == start {
                    break;
                }
            }
            // The ring becomes the front's inner loop; the backside goes.
            out.loops.get(ring).and(out.faces.get(front))?;
            out.set_loop_face(ring, front);
            out.add_face_inner_loop(front, ring);
            out.take_face(back);
            // Each moved half-edge runs along its twin reversed: its pcurve
            // on the front is the twin's, reversed.
            for h in moved {
                let twin = out.half_edges[h].mate()?;
                let reversed = out.half_edges[twin].pcurve.as_ref().map(|p| p.reversed());
                out.set_fin_pcurve(h, reversed);
            }
        }
        // The backside closed the pair round the solid region the
        // constructor made; with it gone the shell is open and settles
        // into the void about it, both sides of the face in one shell.
        out.settle_open_shells();
        (out.body_kind() == popkern_core::topology::BodyKind::Sheet).then_some(out)
    })
}

/// Give every boundary half-edge without a twin (a sheet whose faces
/// were retired to an open boundary) a twin of its own: reversed, on
/// the same face, in a loop no face lists — the mirror form the view
/// already presents, so the graph registers the free edge once.
fn twin_open_boundary(
    view: &mut BRep,
) -> std::collections::BTreeSet<popkern_core::topology::EdgeHandle> {
    let mut opened = std::collections::BTreeSet::new();
    use popkern_core::topology::{HalfEdge, Loop};
    let open: Vec<_> = view
        .half_edges
        .iter()
        .filter(|(_, h)| !h.mate().is_some_and(|m| view.half_edges.contains_key(m)))
        .map(|(k, _)| k)
        .collect();
    for h in open {
        let (face, end, edge, pcurve) = {
            let he = &view.half_edges[h];
            let Some(face) = view.loops.get(he.loop_).map(|l| l.face) else {
                continue;
            };
            let Some(end) = view.half_edges.get(he.next).map(|n| n.origin) else {
                continue;
            };
            (face, end, he.edge, he.pcurve.as_ref().map(|p| p.reversed()))
        };
        let ring = view.add_loop(Loop {
            half_edge: h,
            face,
            vertex: None,
        });
        let twin = view.add_fin(HalfEdge {
            origin: end,
            ring: RadialLinks::pair(h),
            next: h,
            prev: h,
            edge,
            loop_: ring,
            pcurve,
        });
        view.set_fin_next(twin, twin);
        view.set_fin_prev(twin, twin);
        view.set_loop_start(ring, twin);
        view.set_fin_mate(h, twin);
        // The edge is the sheet's open boundary although the view gives
        // it two uses of one face (on a periodic face they would read as
        // the seam): the caller is told which edges these are.
        opened.insert(edge);
    }
    opened
}

#[cfg(test)]
#[path = "lamina_tests.rs"]
mod tests;

/// `sheet` as the boolean pipeline reads it: each face lists no
/// free-boundary mirror among its inner loops (`BRep::is_mirror_loop`).
/// The mirror's half-edges stay, twinned to the outer loop's, but no
/// face lists them, so no hole or containment test reads the mirror
/// as a hole and the graph registers each free edge once — a lamina's
/// free edge in the complex.
/// Returns the view and the sheet's open boundary edges in it (each
/// carries two uses of one face in the view, so the ring does not read
/// it as free).
pub(crate) fn pipeline_view(
    sheet: &BRep,
) -> (
    BRep,
    std::collections::BTreeSet<popkern_core::topology::EdgeHandle>,
) {
    let mut view = sheet.clone();
    let mut opened = twin_open_boundary(&mut view);
    // A sheet whose free boundary is already a mirror loop pairs it with
    // the outer loop: those edges are its open boundary too.
    opened.extend(
        view.edges
            .keys()
            .filter(|&e| view.is_mirrored_boundary_edge(e)),
    );
    let faces: Vec<FaceHandle> = view.faces.keys().collect();
    for face in faces {
        let mirrors: Vec<_> = view.faces[face]
            .inner_loops
            .iter()
            .copied()
            .filter(|&l| sheet.is_mirror_loop(face, l))
            .collect();
        view.retain_face_inner_loops(face, |l| !mirrors.contains(l));
    }
    (view, opened)
}
