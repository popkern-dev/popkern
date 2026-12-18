//! Coincident-span registry for the cellular assembler: two graph
//! pairs that connect the same two points with the same curve
//! midpoint are ONE brep edge (an intersection record that runs along
//! an edge the operand already has, or a boundary piece and its
//! overlap record on a flush interface).
//!
//! Coincidence is judged at the boolean's tolerance, not by node
//! identity: at the 1e-3 tolerance a marcher's record along a torus's
//! equator quarter starts at its own node 1.7e-5 from the original's
//! vertex, and an exact-node key unified four of eight quarters —
//! the annulus then consumed halves the bottom faces had claimed,
//! every ring re-wired reversed, and the served body kept two torus
//! faces with curveless edges (PK-420). An exact key is still tried
//! first (the tuned fast path); a tolerance scan over the registered
//! spans decides the rest.
//!
//! The scan compares GEOMETRY, not parameterisations (PK-777): a rod
//! cap's rim piece is an angle-parameterised arc while the flush box's
//! overlap record on the same arc is a rational quarter-circle span,
//! and their parameter midpoints coincide only on spans symmetric about
//! the quarter grid. With the rod's seam inside the overlap the two
//! midpoints sat 0.14 apart on one arc, the pairs became two edges each
//! used once, and the union declined non-manifold at every seam angle
//! off the axis line. Two spans with matching ends are one edge when
//! each one's midpoint lies on the other's piece; two distinct curves
//! through one node pair (a lens) fail that in both directions. The
//! on-piece band is the LINEAR tolerance, not the 10x endpoint gate: the
//! seam-straddling spans agree to 4e-15, while a cap plane 1e-6 past a
//! ring's extreme leaves a lens 1e-6 wide whose two curves sat inside
//! the 10x gate, were unified, and the union served 3.7 (1.3e-5) off
//! its volume (measured, tangent_boss_union at 8c35140c, against the
//! fuse volumes OCC computes 1e-3 and 2e-3 away; OCC's own fuse is
//! wrong that close). Since PK-780's closed-record projection that
//! lens no longer reaches the registry, so no fixture separates the
//! two bands today; the linear band stays as the coincidence rule.

use popkern_math::hash::FastHashMap as HashMap;

use popkern_core::geometry::Point3;
use popkern_core::topology::BRep;

use crate::merge::graph::IntersectionGraph;
use crate::merge::graph_duplicates::closest_on_piece;

/// Registered spans: `(start, end, midpoint, edge key)`.
pub(crate) struct SpanRegistry {
    exact: HashMap<(usize, usize, i64, i64, i64), usize>,
    spans: Vec<(Point3, Point3, Point3, usize)>,
    /// Span indices by the grid cell (side 4·`gate`) of their first
    /// end: a span matching a query has that end within `gate` of one
    /// of the query's ends, so it sits in a cell that end's `gate` box
    /// overlaps. The scan over every span was quadratic in edge count
    /// (PK-802).
    cells: HashMap<(i64, i64, i64), Vec<usize>>,
    gate: f64,
    coincide: f64,
}

impl SpanRegistry {
    /// `gate` is the distance within which two spans' ends and
    /// midpoints are the same point; `coincide` (the linear tolerance)
    /// is the band within which one span's midpoint lies on the other's
    /// curve piece.
    pub(crate) fn new(gate: f64, coincide: f64) -> Self {
        Self {
            exact: HashMap::default(),
            spans: Vec::new(),
            cells: HashMap::default(),
            gate,
            coincide,
        }
    }

    fn exact_key(nodes: (usize, usize), mid: Point3) -> (usize, usize, i64, i64, i64) {
        let (lo, hi) = (nodes.0.min(nodes.1), nodes.0.max(nodes.1));
        // A grid tuned at the resolution of its day: an absolute 1e-6 cell
        // took two spans of a small part for one (fixed-resolution.md S2).
        let cell = 1.0e-6 * popkern_core::tuned_scale();
        let q = |v: f64| (v / cell).round() as i64;
        (lo, hi, q(mid.x), q(mid.y), q(mid.z))
    }

    /// The key of a registered span coincident with graph pair `key`'s
    /// span `(a, b, mid)`, in either direction.
    pub(crate) fn prior_for(
        &self,
        graph: &IntersectionGraph,
        operands: &[&BRep],
        key: usize,
        (nodes, a, b, mid): ((usize, usize), Point3, Point3, Point3),
    ) -> Option<usize> {
        if let Some(&prior) = self.exact.get(&Self::exact_key(nodes, mid)) {
            return Some(prior);
        }
        let (g, on) = (self.gate, self.coincide);
        let mut candidates: Vec<usize> = Vec::new();
        for end in [a, b] {
            // The cells `end ± gate` overlaps (1-2 per axis).
            let lo = self.cell(&Point3::new(end.x - g, end.y - g, end.z - g));
            let hi = self.cell(&Point3::new(end.x + g, end.y + g, end.z + g));
            for x in lo.0..=hi.0 {
                for y in lo.1..=hi.1 {
                    for z in lo.2..=hi.2 {
                        if let Some(ids) = self.cells.get(&(x, y, z)) {
                            candidates.extend_from_slice(ids);
                        }
                    }
                }
            }
        }
        // Registration order, as the full scan visited them.
        candidates.sort_unstable();
        candidates.dedup();
        candidates
            .into_iter()
            .map(|i| &self.spans[i])
            .find(|(pa, pb, pm, prior)| {
                let same_ends = (pa.distance_to(&a) <= g && pb.distance_to(&b) <= g)
                    || (pa.distance_to(&b) <= g && pb.distance_to(&a) <= g);
                // A record carries its fit's deviation off its surfaces
                // on top of the tolerance, as its ends do in the vertex
                // table (`candidates::record_fit_deviation`).
                let band = on
                    + record_deviation(graph, operands, key, &mid)
                        .max(record_deviation(graph, operands, *prior, pm));
                same_ends
                    && (pm.distance_to(&mid) <= band
                        || (piece_distance(graph, *prior, &mid) <= band
                            && piece_distance(graph, key, pm) <= band))
            })
            .map(|(_, _, _, prior)| *prior)
    }

    /// Register a span under `key`.
    pub(crate) fn register(
        &mut self,
        nodes: (usize, usize),
        a: Point3,
        b: Point3,
        mid: Point3,
        key: usize,
    ) {
        self.exact.insert(Self::exact_key(nodes, mid), key);
        let cell = self.cell(&a);
        self.cells.entry(cell).or_default().push(self.spans.len());
        self.spans.push((a, b, mid, key));
    }

    /// The grid cell (side 4·`gate`) holding `p` (a non-positive gate
    /// collapses every point into one cell — the full scan).
    fn cell(&self, p: &Point3) -> (i64, i64, i64) {
        if self.gate.is_nan() || self.gate <= 0.0 {
            return (0, 0, 0);
        }
        let side = 4.0 * self.gate;
        let q = |v: f64| (v / side).floor() as i64;
        (q(p.x), q(p.y), q(p.z))
    }
}

/// Whether graph pair `key` runs the same way along its span as `prior`,
/// the span's registered pair. An open span's ends say so: `key`'s
/// start lies at `prior`'s start or at its end. A closed span (a ring
/// through one node, the circle where an ice-cream cone's rim meets its
/// ball tangentially when both seams pass through one point of it) has
/// its start at both ends, and the ends always read "the same way": the
/// ball's copy of the circle ran opposite the cone's, its fins lifted
/// reversed, the radial order wired every shell across the wrong faces
/// and the union served the sliver between cone and ball (PK-1133). There
/// the curves' leaving tangents decide. `gate` is the distance within
/// which two points are one.
pub(crate) fn runs_same_way(
    graph: &IntersectionGraph,
    key: usize,
    prior: usize,
    gate: f64,
) -> bool {
    let start = |k: usize| graph.nodes[graph.half_edges[k].origin].position;
    let end = |k: usize| graph.nodes[graph.half_edges[graph.half_edges[k].twin].origin].position;
    let here = start(key);
    let (to_start, to_end) = (
        here.distance_to(&start(prior)),
        here.distance_to(&end(prior)),
    );
    let closed = |k: usize| start(k).distance_to(&end(k)) <= gate;
    if !(closed(key) && closed(prior)) {
        return to_start <= to_end;
    }
    match (leaving_tangent(graph, key), leaving_tangent(graph, prior)) {
        (Some(a), Some(b)) => a.dot(&b) >= 0.0,
        _ => to_start <= to_end,
    }
}

/// The unit tangent with which graph pair `key` leaves its start: its
/// curve's (stored on either half, running from the pair's first half's
/// origin) derivative at `t_start`, taken towards `t_end`.
fn leaving_tangent(graph: &IntersectionGraph, key: usize) -> Option<popkern_core::geometry::Vec3> {
    use popkern_core::geometry::curve::CurveEval;
    let he = &graph.half_edges[key];
    let curve = he
        .curve
        .as_ref()
        .or_else(|| graph.half_edges[he.twin].curve.as_ref())?;
    let d = curve.geometry.derivative_at(curve.t_start, 1);
    let d = if curve.t_end < curve.t_start {
        d * -1.0
    } else {
        d
    };
    d.normalized()
}

/// The distance from `p` to graph pair `key`'s curve PIECE (its own
/// parameter window); a curveless pair is its straight chord.
/// How far point `p` of graph pair `key` lies off the farther of the
/// two faces' surfaces it was intersected from, when it is a record (an
/// operand's own edge: zero).
fn record_deviation(graph: &IntersectionGraph, operands: &[&BRep], key: usize, p: &Point3) -> f64 {
    use popkern_core::geometry::surface::SurfaceEval as _;
    let crate::merge::graph::EdgeSource::Shared {
        face_a,
        face_b,
        operands: [oa, ob],
    } = graph.half_edges[key].source
    else {
        return 0.0;
    };
    let off = |operand: crate::merge::graph::Operand, face| {
        operands
            .get(operand.index())
            .and_then(|b| b.faces.get(face))
            .and_then(|f| f.surface.as_ref())
            .and_then(|s| {
                let (u, v) = s.geometry.closest_point(p)?;
                Some(s.geometry.point_at(u, v).distance_to(p))
            })
            .unwrap_or(0.0)
    };
    off(oa, face_a).max(off(ob, face_b))
}

fn piece_distance(graph: &IntersectionGraph, key: usize, p: &Point3) -> f64 {
    let he = &graph.half_edges[key];
    match he
        .curve
        .as_ref()
        .or_else(|| graph.half_edges[he.twin].curve.as_ref())
    {
        Some(curve) => closest_on_piece(curve, p).1,
        None => {
            let a = graph.nodes[he.origin].position;
            let b = graph.nodes[graph.half_edges[he.twin].origin].position;
            let ab = b - a;
            let len2 = ab.dot(&ab);
            let s = if len2 > 0.0 {
                ((*p - a).dot(&ab) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (a + ab * s).distance_to(p)
        }
    }
}

#[cfg(test)]
#[path = "assemble_span_unify_tests.rs"]
mod tests;
