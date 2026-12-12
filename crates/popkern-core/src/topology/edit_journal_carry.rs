//! Whether an edge copied from another body is still that body's edge
//! (PK-1394). An operation that edits a body in place reads what it
//! changed from the journal alone. One that builds a fresh result (the
//! cellular boolean) creates every entity, so the journal cannot say
//! a copied edge is unchanged: it compares the copy with its source once,
//! where the copy is finished, takes its mark there, and reads every
//! later write from the journal.

use crate::geometry::Point3;
use crate::geometry::pcurve::Pcurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::topology::{BRep, EdgeHandle, HalfEdgeHandle};

/// The positions of the ends of the edge whose canonical half-edge is
/// `he`, as bit patterns in a canonical order.
fn end_keys(b: &BRep, he: HalfEdgeHandle) -> Option<[(u64, u64, u64); 2]> {
    let h = b.half_edges.get(he)?;
    let next = b.half_edges.get(h.next)?;
    let key = |x: Point3| (x.x.to_bits(), x.y.to_bits(), x.z.to_bits());
    let p = key(b.vertices.get(h.origin)?.position);
    let q = key(b.vertices.get(next.origin)?.position);
    Some(if p <= q { [p, q] } else { [q, p] })
}

fn fin_surface(b: &BRep, h: HalfEdgeHandle) -> Option<&SurfaceGeometry> {
    let he = b.half_edges.get(h)?;
    let face = b.faces.get(b.loops.get(he.loop_)?.face)?;
    face.surface.as_ref().map(|s| &s.geometry)
}

impl BRep {
    /// Whether edge `e` equals edge `se` of `source` by value: its curve
    /// (run either way), its ends, and every fin's pcurve (or its
    /// reverse) on the same surface as a fin of the source. A fin whose
    /// trim stands as in its source but whose face took a coincident
    /// neighbour's surface strays from it (a carried edge 3.9e-6 off in
    /// an N-ary union), so the surface is part of the comparison.
    pub fn edge_equals(&self, e: EdgeHandle, source: &BRep, se: EdgeHandle) -> bool {
        let (Some(r), Some(s)) = (self.edges.get(e), source.edges.get(se)) else {
            return false;
        };
        let same_curve = match (&r.curve, &s.curve) {
            (None, None) => true,
            (Some(a), Some(b)) => {
                a.geometry == b.geometry
                    && ((a.t_start, a.t_end) == (b.t_start, b.t_end)
                        || (a.t_start, a.t_end) == (b.t_end, b.t_start))
            }
            _ => false,
        };
        if !same_curve {
            return false;
        }
        let ends = end_keys(self, r.half_edge);
        if ends.is_none() || ends != end_keys(source, s.half_edge) {
            return false;
        }
        let source_fins: Vec<(&Pcurve, Option<&SurfaceGeometry>)> = source
            .edge_fins(se)
            .into_iter()
            .filter_map(|h| {
                Some((
                    source.half_edges.get(h)?.pcurve.as_ref()?,
                    fin_surface(source, h),
                ))
            })
            .collect();
        self.edge_fins(e).into_iter().all(|h| {
            let Some(pc) = self.half_edges.get(h).and_then(|he| he.pcurve.as_ref()) else {
                return false;
            };
            let on = fin_surface(self, h);
            let same_surface = |ss: &Option<&SurfaceGeometry>| match (ss, &on) {
                (Some(a), Some(b)) => std::ptr::eq(*a, *b) || a == b,
                (None, None) => true,
                _ => false,
            };
            source_fins
                .iter()
                .any(|(st, ss)| same_surface(ss) && (*st == pc || st.reversed() == *pc))
        })
    }
}
