//! A face's two corners at a vertex it meets twice, paired as its
//! interior meets the vertex (PK-1129).
//!
//! A face meeting a vertex twice has two corners there: each a fin
//! arriving and the fin leaving after it, its interior the wedge from
//! the leaving fin counter-clockwise, about the face's folded normal, to
//! the arriving one (`imprint_edge_pinch`). Paired right, each wedge
//! holds none of the face's other fins at the vertex and the faces round
//! it close into one fan. Paired across, each corner sweeps the sector
//! between the face's two wedges, which another face holds, and the
//! vertex reads as two fans: where pieces touch.
//!
//! Construction can cross them. A face holding two opposite sectors of
//! a crossing of two records on its surface (joined round a cone) came
//! out of the partition's walk with the lens between the records'
//! second crossings as an inner loop touching the outer loop at both
//! ends; the keyhole splice at one end left the other crossed inside the
//! merged loop, and the three-body union declined as non-manifold at a
//! point no two operands touch (scene 222).
//!
//! Swapping the two corners is one Euler step either way: two loops are
//! joined there (`join_loops_at_vertex`), one loop passing twice is
//! parted (`split_loop_at_vertex`). The swap is kept only when the
//! wedges it leaves hold no fin, read off chords at two scales as an
//! imprint's wedge is; an undecided reading keeps the face as it is.

use super::imprint_edge_pinch::{ANGLE_MARGIN, CUT_FRACTION, Run};
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{PortableMath, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, HalfEdgeHandle, LoopHandle, VertexHandle};

impl BRep {
    /// Swap `face`'s corners at each vertex it meets twice where its
    /// wedges hold another of its fins and the swapped ones hold none;
    /// returns the swaps made. Only vertices the body is not a manifold
    /// at are read (a right pairing closes the fan). The caller names
    /// the faces whose corners were paired blind (a splice at a shared
    /// vertex): over every face it would also read a real pinch, whose
    /// two fans one face's wedges cannot tell from crossed corners.
    pub fn repair_pinch_corners_on(&mut self, face: FaceHandle) -> usize {
        let mut repaired = 0;
        for v in self.twice_met_vertices(face) {
            if self.vertex_neighbourhood(v).is_manifold()
                || self.wedges_hold_no_fin(face, v) != Some(false)
            {
                continue;
            }
            let mut staged = self.clone();
            if staged.swap_corners(face, v).is_some()
                && staged.wedges_hold_no_fin(face, v) == Some(true)
            {
                *self = staged;
                repaired += 1;
            }
        }
        repaired
    }

    /// The vertices `face`'s loops leave exactly twice.
    fn twice_met_vertices(&self, face: FaceHandle) -> Vec<VertexHandle> {
        let mut count: popkern_math::hash::FastHashMap<VertexHandle, usize> =
            popkern_math::hash::FastHashMap::default();
        for h in self.face_fins(face) {
            *count.entry(self.half_edges[h].origin).or_default() += 1;
        }
        let mut twice: Vec<VertexHandle> = count
            .into_iter()
            .filter(|&(_, n)| n == 2)
            .map(|(v, _)| v)
            .collect();
        twice.sort();
        twice
    }

    /// Swap `face`'s two corners at `v`: join its two loops there, or
    /// part the one loop passing twice.
    fn swap_corners(&mut self, face: FaceHandle, v: VertexHandle) -> Option<()> {
        let leaving: Vec<(HalfEdgeHandle, LoopHandle)> = self
            .face_fins(face)
            .into_iter()
            .filter(|&h| self.half_edges[h].origin == v)
            .map(|h| (h, self.half_edges[h].loop_))
            .collect();
        let [(_, la), (_, lb)] = leaving[..] else {
            return None;
        };
        if la == lb {
            self.split_loop_at_vertex(face, la, v).ok().map(|_| ())
        } else {
            let outer = self.faces.get(face)?.outer_loop;
            let (keep, absorb) = if lb == outer { (lb, la) } else { (la, lb) };
            self.join_loops_at_vertex(face, keep, absorb, v).ok()
        }
    }

    /// Whether each of `face`'s wedges at `v` (it meets `v` twice) holds
    /// none of its other fins there: `None` when the chords cannot be
    /// read, the two scales disagree, a corner opens unlike at the two
    /// scales (a cusp), or a fin stands in a wedge within
    /// the linear reach of its sides (tangent cusps overlapping within
    /// the tolerance touch, PK-1131: two cylinders crossing within half
    /// a tolerance pinch, and swapping their corners served the pinch
    /// glued).
    pub(crate) fn wedges_hold_no_fin(&self, face: FaceHandle, v: VertexHandle) -> Option<bool> {
        let p = self.vertices.get(v)?.position;
        let surface = self.faces.get(face)?.surface.as_ref()?;
        let n = project_point_to_uv(&surface.geometry, &p)
            .and_then(|(u, w)| surface.folded_normal(u, w))?;
        let leaving: Vec<HalfEdgeHandle> = self
            .face_fins(face)
            .into_iter()
            .filter(|&h| self.half_edges[h].origin == v)
            .collect();
        if leaving.len() != 2 {
            return None;
        }
        // Each corner: its leaving run and the run arriving before it.
        let mut corners: Vec<(Run<'_>, Run<'_>)> = Vec::with_capacity(2);
        for &h in &leaving {
            let prev = self.half_edges[h].prev;
            corners.push((self.fin_run(h, true)?, self.fin_run(prev, false)?));
        }
        let shortest = corners
            .iter()
            .flat_map(|(o, b)| [o.reach(&p), b.reach(&p)])
            .fold(f64::INFINITY, f64::min);
        if !(shortest.is_finite() && shortest > 0.0) {
            return None;
        }
        let reach = Tolerance::default().linear_reach();
        // The verdict at scale `s` and each corner's opening there.
        let read = |s: f64| -> Option<(bool, [f64; 2])> {
            // Each chord's direction in the tangent plane and its length.
            let chord = |run: &Run| -> Option<(Vec3, f64)> {
                let d = run.cut(&p, s)? - p;
                let flat = d - n * d.dot(&n);
                Some((flat.normalized()?, flat.length()))
            };
            let dirs: Vec<((Vec3, f64), (Vec3, f64))> = corners
                .iter()
                .map(|(o, b)| Some((chord(o)?, chord(b)?)))
                .collect::<Option<_>>()?;
            let mut openings = [0.0; 2];
            let mut held = false;
            for (i, ((e1, _), (b, _))) in dirs.iter().enumerate() {
                let e2 = n.cross(e1);
                let angle = |x: &Vec3| {
                    crate::geometry::chart::ops::reduce(
                        x.dot(&e2).patan2(x.dot(e1)),
                        std::f64::consts::TAU,
                    )
                };
                let ab = angle(b);
                openings[i] = ab.min(std::f64::consts::TAU - ab);
                let (o2, b2) = dirs[1 - i];
                for (x, length) in [o2, b2] {
                    let ax = angle(&x);
                    if ax > ANGLE_MARGIN && ax < ab - ANGLE_MARGIN {
                        // Held only past the tolerance from both sides:
                        // cusps overlapping within it are a touch.
                        let side = ax.min(ab - ax).min(std::f64::consts::FRAC_PI_2);
                        if length * side.psin() <= reach {
                            return None;
                        }
                        held = true;
                    }
                }
            }
            Some((!held, openings))
        };
        let s = CUT_FRACTION * shortest;
        let ((wide, at_s), (narrow, at_tenth)) = (read(s)?, read(0.1 * s)?);
        // A corner whose opening shrinks with the scale is a cusp (a
        // tangent crossing's sector): which side of it a chord falls on
        // is not decided, and a cusp read as its reflex complement holds
        // the other sector. Only corners opening alike at both scales
        // are read; a slit (both fins along one edge) opens nothing at
        // either.
        let alike = at_s
            .iter()
            .zip(at_tenth.iter())
            .all(|(&a, &b)| (a - b).abs() <= ANGLE_MARGIN || (a <= 2.0 * b && b <= 2.0 * a));
        (alike && wide == narrow).then_some(wide)
    }
}

#[cfg(test)]
#[path = "pinch_corners_tests.rs"]
mod tests;
