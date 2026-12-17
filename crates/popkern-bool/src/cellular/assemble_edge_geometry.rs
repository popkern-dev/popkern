//! Edge-curve and pcurve attachment for the cellular assembly —
//! split from `cellular/assemble.rs` under the structural line budget.

use popkern_core::{
    constructors::builder::BRepBuilder,
    geometry::Point3,
    geometry::curve::{CurveGeometry, CurveOnEdge},
    topology::EdgeHandle,
};

use crate::merge::graph::IntersectionGraph;

/// Attach curve geometry to a freshly created edge.
///
/// For shared (intersection) edges and self-loops: the graph's actual
/// intersection curve, aligned to the canonical edge direction (na→nb)
/// — both incident faces share the exact same [`CurveOnEdge`],
/// enforcing the shared-geometry principle (spec §4.5, §9.2) for
/// watertightness. For original/split edges: adopt the stored curve
/// when its endpoints coincide with this edge's nodes — an untouched
/// curved boundary edge synthesized as a line degraded arcs to their
/// chords (a cylinder wall's bottom arc and the wedge ellipse both
/// flattened; the chord then generated phantom edge-face hits and the
/// mesher's boundary-first pass bailed on the off-surface curve).
/// Widen `body`'s imprecision ceiling to its operands': a body scaled a
/// thousandfold carries a ceiling a thousandfold wider (`refit` scales
/// it), and the bare default stamped on its boolean declined a piece of
/// its 9.1e-4 rim edge measured at 9.5e-4 (1440).
pub(crate) fn carry_imprecision_ceiling(
    body: &mut popkern_core::topology::BRep,
    operands: &[&popkern_core::topology::BRep],
) {
    for b in operands {
        body.max_imprecision = body.max_imprecision.max(b.max_imprecision);
    }
}

/// Fragments of a SPLIT curved edge whose stored curve spans the whole
/// original go through subrange + end-heal; otherwise a line from the
/// endpoints.
pub(super) fn attach_edge_curve(
    builder: &mut BRepBuilder,
    graph: &IntersectionGraph,
    sample_ghe: usize,
    edge_h: EdgeHandle,
    na: usize,
    nb: usize,
) {
    // An operand edge's pieces keep the accuracy its curve was built to
    // where that is coarser than the boolean's (`edge_tolerances`), and
    // the body's imprecision bound admits it as the operand's did.
    if let crate::merge::graph::EdgeSource::Original(o, e)
    | crate::merge::graph::EdgeSource::Split {
        operand: o,
        original: e,
    } = graph.half_edges[sample_ghe].source
        && let Some(&t) = graph.edge_tolerances.get(&(o, e))
        && t > graph.linear
    {
        let body = builder.brep_mut();
        if body.edges.contains_key(edge_h) {
            body.carry_edge_tolerance(edge_h, t);
            body.max_imprecision = body.max_imprecision.max(t);
        }
    }
    let is_shared = matches!(
        graph.half_edges[sample_ghe].source,
        crate::merge::graph::EdgeSource::Shared { .. }
    );
    if is_shared || na == nb {
        let (curve_he, curve_ref) = if graph.half_edges[sample_ghe].curve.is_some() {
            (sample_ghe, graph.half_edges[sample_ghe].curve.as_ref())
        } else {
            let twin = graph.half_edges[sample_ghe].twin;
            (twin, graph.half_edges[twin].curve.as_ref())
        };

        if let Some(curve) = curve_ref {
            let curve_origin = graph.half_edges[curve_he].origin;
            let mut aligned = curve.clone();
            if curve_origin != na && na != nb {
                // Curve goes nb→na but we need na→nb: swap parameters.
                std::mem::swap(&mut aligned.t_start, &mut aligned.t_end);
            }
            if popkern_core::trace::trace_enabled("boolean") {
                eprintln!(
                    "  [assemble] set curve on key {sample_ghe}: t [{:.3},{:.3}]",
                    aligned.t_start, aligned.t_end
                );
            }
            builder.set_edge_curve(edge_h, aligned);
        } else if popkern_core::trace::trace_enabled("boolean") {
            eprintln!(
                "  [assemble] shared/self-loop edge key {sample_ghe} ({na},{nb}): NO CURVE on either half"
            );
        }
    } else {
        let p_start = graph.nodes[na].position;
        let p_end = graph.nodes[nb].position;
        let stored = graph.half_edges[sample_ghe].curve.as_ref().or_else(|| {
            graph.half_edges[graph.half_edges[sample_ghe].twin]
                .curve
                .as_ref()
        });
        let adopted = stored.and_then(|c| {
            use popkern_core::geometry::curve::CurveEval;
            let c0 = c.geometry.point_at(c.t_start);
            let c1 = c.geometry.point_at(c.t_end);
            let tol = 1.0e-6;
            if c0.distance_to(&p_start) < tol && c1.distance_to(&p_end) < tol {
                Some(c.clone())
            } else if c0.distance_to(&p_end) < tol && c1.distance_to(&p_start) < tol {
                let mut rev = c.clone();
                std::mem::swap(&mut rev.t_start, &mut rev.t_end);
                Some(rev)
            } else {
                crate::merge::assemble::subrange_healed_curve(c, &p_start, &p_end)
            }
        });
        if let Some(curve) = adopted {
            builder.set_edge_curve(edge_h, curve);
        } else {
            let dir = p_end - p_start;
            let len = dir.length();
            if len > 1e-12 {
                let line = CurveOnEdge {
                    geometry: CurveGeometry::Line {
                        origin: p_start,
                        direction: dir * (1.0 / len),
                    },
                    t_start: 0.0,
                    t_end: len,
                };
                builder.set_edge_curve(edge_h, line);
            }
        }
    }
}

/// The stored pcurve for traversal direction `ghe` in `face_ref`'s
/// chart — the same per-face UV-space correction graph-merge's
/// assembly applies (a Shared pair stores face_a's chart on the
/// forward half and face_b's on the twin; a fragment walking the
/// "wrong" direction must borrow the twin's chart REVERSED).
///
/// The cellular assembly historically wired NO pcurves at all and
/// left every border to the projection recompute, which replaces
/// exact authored charts with fitted approximations (measured on the
/// spring end grind: the wall's degree-1 seam/rim border lines came
/// back as 23-control-point fits, and the NEXT boolean's UV clip
/// counted a phantom second crossing against the wiggle, collapsed
/// the 5.6e-4 corner-connector trim to a point, and the face split
/// failed the whole subtraction).
pub(super) fn pcurve_for_face(
    graph: &IntersectionGraph,
    ghe: usize,
    face_ref: &crate::merge::graph::FaceRef,
) -> Option<popkern_core::geometry::pcurve::Pcurve> {
    let twin = graph.half_edges[ghe].twin;
    if graph.half_edges[ghe].face.as_ref() == Some(face_ref) {
        return graph.half_edges[ghe].pcurve.clone();
    }
    if graph.half_edges[twin].face.as_ref() == Some(face_ref) {
        return graph.half_edges[twin].pcurve.as_ref().map(|p| p.reversed());
    }
    // Neither half lies on this face: the fragment walks an edge
    // registered to another face (a duplicate's surviving half, a sheet's
    // free edge flush on a block side), whose stored chart is that
    // face's. Handed over, it put a side plane's (x, 5 - z) chart on a
    // B-spline dome's boundary, 4e7 off the dome (PK-1211); none leaves
    // the projection recompute to author it on this face.
    None
}

/// Orient `pc` to the BRep half-edge pcurve convention: the edge's
/// canonical half-edge traces the edge curve FORWARD, its twin
/// backward. Judged by sampled comparison — the graph carries at
/// least three pcurve direction conventions (record-forward on BOTH
/// halves at Shared insertion, traversal-direction on walker
/// re-authored loops, per-side image cuts on split pieces), so no
/// ownership rule can decide direction; the geometry can (measured:
/// the ownership-rule install shipped both hole-rim pcurves of
/// cube−cylinder direction-reversed, 0.6 stale on the PK-287 gate).
/// A half-edge whose edge has no curve, or whose face surface is
/// unavailable, keeps the pcurve as handed.
pub(crate) fn orient_pcurve_to_half_edge(
    brep: &popkern_core::topology::BRep,
    he: popkern_core::topology::HalfEdgeHandle,
    pc: popkern_core::geometry::pcurve::Pcurve,
    surface: Option<&popkern_core::geometry::surface::SurfaceGeometry>,
) -> popkern_core::geometry::pcurve::Pcurve {
    use popkern_core::geometry::curve::CurveEval;
    use popkern_core::geometry::surface::SurfaceEval;
    let Some(surface) = surface else { return pc };
    let Some(he_data) = brep.half_edges.get(he) else {
        return pc;
    };
    let Some(edge) = brep.edges.get(he_data.edge) else {
        return pc;
    };
    let Some(curve) = edge.curve.as_ref() else {
        return pc;
    };
    let forward = edge.half_edge == he;
    let (pt0, pt1) = pc.parameter_range();
    let mut d_fwd = 0.0;
    let mut d_rev = 0.0;
    for frac in [0.25, 0.5, 0.75] {
        let t = if forward {
            curve.t_start + (curve.t_end - curve.t_start) * frac
        } else {
            curve.t_end + (curve.t_start - curve.t_end) * frac
        };
        let p3d = curve.geometry.point_at(t);
        let uv_f = pc.point_at(pt0 + (pt1 - pt0) * frac);
        let uv_r = pc.point_at(pt1 + (pt0 - pt1) * frac);
        d_fwd += surface.point_at(uv_f.x, uv_f.y).distance_to(&p3d);
        d_rev += surface.point_at(uv_r.x, uv_r.y).distance_to(&p3d);
    }
    if d_rev < d_fwd { pc.reversed() } else { pc }
}

/// Midpoint-of-curve sample used by the span-unification registry.
pub(crate) fn span_sample_points(
    graph: &IntersectionGraph,
    key: usize,
) -> ((usize, usize), Point3, Point3, Point3) {
    use popkern_core::geometry::curve::CurveEval;
    let na = graph.half_edges[key].origin;
    let nb = graph.half_edges[graph.half_edges[key].twin].origin;
    let (pa, pb) = (graph.nodes[na].position, graph.nodes[nb].position);
    let mid = graph.half_edges[key]
        .curve
        .as_ref()
        .or_else(|| graph.half_edges[graph.half_edges[key].twin].curve.as_ref())
        .map(|c| c.geometry.point_at(0.5 * (c.t_start + c.t_end)))
        .unwrap_or_else(|| {
            Point3::new(
                0.5 * (pa.x + pb.x),
                0.5 * (pa.y + pb.y),
                0.5 * (pa.z + pb.z),
            )
        });
    ((na, nb), pa, pb, mid)
}

/// Install `frag`'s pcurve for graph half-edge `ghe` on the wired BRep
/// half-edge `he`.
///
/// Installed: every piece on a NURBS chart (the projection recompute
/// LOSES exactness there — PK-441 scoping), and every UNSPLIT, OPEN
/// original piece on any chart (PK-802: the recompute refit every
/// untouched edge of the body per boolean). Split and record pieces on
/// analytic charts are left to the recompute's exact Linear/Arc authors
/// (installing them regressed the chamfered-socket corpus, 898 open
/// mesh edges). So are CLOSED original rims on analytic charts: their
/// curve and pcurve starts differ, the sampled orientation picks the
/// wrong sense (measured: a deep-plunge thread cut stranded 10 record
/// sides), and installing them as stored wound a bored tube's cap hole
/// with its rim.
pub(super) fn install_fragment_pcurve(
    bld: &mut popkern_core::constructors::builder::BRepBuilder,
    he: popkern_core::topology::HalfEdgeHandle,
    graph: &IntersectionGraph,
    ghe: usize,
    frag: &crate::merge::walk::Fragment,
    surface: Option<&popkern_core::geometry::surface::SurfaceGeometry>,
) {
    use popkern_core::geometry::surface::SurfaceGeometry;
    let gh = &graph.half_edges[ghe];
    let open_original =
        gh.source.is_unsplit_original() && gh.origin != graph.half_edges[gh.twin].origin;
    let nurbs_chart = matches!(surface, Some(SurfaceGeometry::Nurbs(_)));
    let Some(surface) = surface.filter(|_| nurbs_chart || open_original) else {
        return; // analytic chart — the recompute authors exact pcurves
    };
    if let Some(pc) = pcurve_for_face(graph, ghe, &frag.face) {
        let pc = orient_pcurve_to_half_edge(bld.brep(), he, pc, Some(surface));
        bld.set_half_edge_pcurve(he, pc);
    }
}

/// Whether the graph edge `key` is degenerate: coincident endpoint
/// nodes and no curve with real extent on either half (a genuine closed
/// rim carries its circle; a stub's curve stays at the point).
pub(super) fn is_degenerate_key(graph: &IntersectionGraph, key: usize) -> bool {
    let na = graph.half_edges[key].origin;
    let nb = graph.half_edges[graph.half_edges[key].twin].origin;
    if graph.nodes[na]
        .position
        .distance_to(&graph.nodes[nb].position)
        >= 1.0e-9
    {
        return false;
    }
    let curve = graph.half_edges[key]
        .curve
        .as_ref()
        .or_else(|| graph.half_edges[graph.half_edges[key].twin].curve.as_ref());
    match curve {
        None => true,
        Some(c) => {
            use popkern_core::geometry::curve::CurveEval;
            let pm = c.geometry.point_at(0.5 * (c.t_start + c.t_end));
            pm.distance_to(&graph.nodes[na].position) < (1.0e-9 * popkern_core::tuned_scale())
        }
    }
}

/// Whether `ring` (graph half-edges) uses each of its result edges once
/// in each direction, through the edges they map to (`edge_he_map`, after
/// coincident spans share one edge): a ring running out and back
/// encloses nothing. A sliver between a record and a boundary piece the
/// span unification gave one edge closes such a ring, and wiring it put
/// the edge's two directions on three fragments, the resolver minting
/// curveless edges for the conflicts (measured: 963, a cylinder crossing
/// a cone at their tangency, B − A; the record ran 1.2e-4 along the
/// cone's seam from the crossing). At the resolution the sliver is one
/// place (PK-1131), and the fragments on either side meet across the
/// edge.
fn ring_runs_out_and_back(
    graph: &IntersectionGraph,
    edge_he_map: &popkern_math::hash::FastHashMap<
        usize,
        (
            popkern_core::topology::HalfEdgeHandle,
            popkern_core::topology::HalfEdgeHandle,
        ),
    >,
    ring: &[usize],
) -> bool {
    let mut uses: popkern_math::hash::FastHashMap<popkern_core::topology::HalfEdgeHandle, i32> =
        popkern_math::hash::FastHashMap::default();
    for &ghe in ring {
        let twin = graph.half_edges[ghe].twin;
        let key = ghe.min(twin);
        if is_degenerate_key(graph, key) {
            continue;
        }
        let Some(&(fwd, _)) = edge_he_map.get(&key) else {
            return false;
        };
        // The edge's two directions count against each other.
        *uses.entry(fwd).or_insert(0) += if ghe == key { 1 } else { -1 };
    }
    !uses.is_empty() && uses.values().all(|&n| n == 0)
}

/// Whether the fragment `frag` holds no hole and its outer ring runs out
/// and back (`ring_runs_out_and_back`): such a fragment is retired.
pub(super) fn encloses_nothing(
    graph: &IntersectionGraph,
    edge_he_map: &popkern_math::hash::FastHashMap<
        usize,
        (
            popkern_core::topology::HalfEdgeHandle,
            popkern_core::topology::HalfEdgeHandle,
        ),
    >,
    frag: &crate::merge::walk::Fragment,
) -> bool {
    let empty =
        frag.inner_loops.is_empty() && ring_runs_out_and_back(graph, edge_he_map, &frag.outer_loop);
    if empty && popkern_core::trace::trace_enabled("boolean") {
        eprintln!(
            "  [assemble] fragment {:?} encloses nothing: retired",
            frag.face
        );
    }
    empty
}
