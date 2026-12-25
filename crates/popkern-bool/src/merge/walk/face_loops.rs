//! The loops one face's half-edges walk into: on the face's parameter
//! chart, or where its chart substrate cannot be built, by 3D Newell
//! normals (PK-104 stage 3).

use popkern_core::attempt::Climb;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_math::hash::FastHashSet as HashSet;

use super::boundary_predicates::{self, node_on_face_boundary};
use super::next_edge::next_around_face;
use super::{chart_subdivision, chart_walk, fragment_chart, walk_loop_measures};
use crate::chart_walk_fallback::{ChartWalkFallbackEvent, ChartWalkFallbackReason};
use crate::merge::graph::{FaceRef, IntersectionGraph, Operand};

popkern_core::ladder! {
    /// How a face's boundary pieces are walked into loops.
    pub(crate) enum FaceWalkRung: "face walk" {
        /// A permutation of the face's chart subdivision, whose checks
        /// (I1 to I5) say when it is whole.
        Chart => "chart walk",
        /// The next piece round each node by the 3D Newell normal.
        Newell => "3D-Newell walk",
    }
}

/// One face's loops, and what a chart walk knows of them.
#[derive(Default)]
pub(super) struct FaceLoops {
    /// The loops, half-edges in order.
    pub loops: Vec<Vec<usize>>,
    /// The chart polylines, the chart's fold sign and its u-period, where
    /// the loops' roles (outer, hole) are read on the chart.
    pub chart_roles: Option<(Vec<chart_walk::ChartPolyline>, f64, Option<f64>)>,
    /// The chart's u-period.
    pub chart_period: Option<f64>,
    /// The walk's own view of the chart.
    pub view: Option<fragment_chart::WalkView>,
}

/// The loops of `face_ref` over `he_indices`; `None` when no walk serves
/// (a test declining both). A chart's decline is added to
/// `walk_fallbacks`, which a failed assembly reports.
#[allow(clippy::too_many_arguments)]
pub(super) fn face_loops(
    graph: &IntersectionGraph,
    face_ref: &FaceRef,
    he_indices: &[usize],
    operands: &[&BRep],
    chart_primary: bool,
    overlap_pairs: &[crate::merge::graph::FacePair],
    tolerance: &Tolerance,
    walk_fallbacks: &mut Vec<(FaceRef, ChartWalkFallbackReason)>,
) -> Option<FaceLoops> {
    let face_hes: HashSet<usize> = he_indices.iter().copied().collect();
    // Every face of a coincident boolean chart-walks too, overlap faces
    // included (PK-107): the substrate's duplicate-cover dedup,
    // gap-substitute completion and interior-graze filter give them the
    // fragments the flush arbitration expects.
    let surface = chart_primary
        .then(|| chart_subdivision::face_surface(face_ref, operands))
        .flatten();
    let mut climb = Climb::new(&FaceWalkRung::ALL);
    while let Some(rung) = climb.next_rung() {
        match rung {
            FaceWalkRung::Chart => {
                let Some(surface) = surface else {
                    climb.skipped("the face has no surface to chart");
                    continue;
                };
                let walked = on_chart(
                    graph,
                    face_ref,
                    he_indices,
                    &face_hes,
                    surface,
                    operands,
                    overlap_pairs,
                    tolerance,
                );
                match walked {
                    Ok(walked) => {
                        climb.served();
                        return Some(walked);
                    }
                    Err(reason) => {
                        walk_fallbacks.push((*face_ref, reason.clone()));
                        climb.fell_back(crate::decision::BoolDecision::ChartWalkFallback(
                            ChartWalkFallbackEvent {
                                operand_a: face_ref.operand == Operand::A,
                                face: face_ref.face,
                                reason,
                            },
                        ));
                    }
                }
            }
            FaceWalkRung::Newell => {
                let loops = by_newell(graph, face_ref, he_indices, &face_hes, operands, tolerance);
                climb.served();
                return Some(FaceLoops {
                    loops,
                    ..Default::default()
                });
            }
        }
    }
    None
}

/// The loops as a permutation of the face's chart subdivision.
#[allow(clippy::too_many_arguments)]
fn on_chart(
    graph: &IntersectionGraph,
    face_ref: &FaceRef,
    he_indices: &[usize],
    face_hes: &HashSet<usize>,
    (surface, orientation): (&popkern_core::geometry::surface::SurfaceGeometry, bool),
    operands: &[&BRep],
    overlap_pairs: &[crate::merge::graph::FacePair],
    tolerance: &Tolerance,
) -> Result<FaceLoops, ChartWalkFallbackReason> {
    let sub = chart_subdivision::build_face_subdivision(
        graph,
        face_ref,
        he_indices,
        surface,
        orientation,
        overlap_pairs,
        operands[face_ref.operand.index()],
        tolerance,
    );
    if !sub.complete() {
        let reason = ChartWalkFallbackReason::Subdivision(sub.report.issues.clone());
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!(
                "  [walk] {face_ref:?}: chart substrate incomplete — 3D-Newell fallback ({reason})"
            );
        }
        return Err(reason);
    }
    let Some(orbits) = chart_walk::walk_chart_orbits(&sub, graph) else {
        if popkern_core::trace::trace_enabled("boolean") {
            eprintln!("  [walk] {face_ref:?}: chart orbit collision — 3D-Newell fallback");
        }
        return Err(ChartWalkFallbackReason::OrbitCollision);
    };
    // Chart-role assembly is scoped to faces whose
    // stored boundary is a SEAM SPINE (every
    // non-record half-edge's twin registered to this
    // same face): there the 3D-Newell election
    // degenerates BY CONSTRUCTION — two anti-parallel
    // border copies measure |N| ≈ 0 (a full sphere's
    // seam orbit lost the outer election to a record
    // triangle). Ordinary faces keep the 3D-Newell
    // election: its size/winding rules carry tuned
    // tool-side semantics (a plane-splitter's cutting
    // face serves BOTH directions of an interior ring
    // as caps) that the pure role model does not
    // reproduce (measured: unscoped roles broke four
    // holder/rail gates).
    let boundary_hes: Vec<usize> = he_indices
        .iter()
        .copied()
        .filter(|&h| {
            !matches!(
                graph.half_edges[h].source,
                crate::merge::graph::EdgeSource::Shared { .. }
            )
        })
        .collect();
    let seam_spine = !boundary_hes.is_empty()
        && boundary_hes
            .iter()
            .all(|&h| face_hes.contains(&graph.half_edges[h].twin));
    // WRAPPING-WALL extension: a closed periodic wall
    // (rims + seam) degenerates the 3D Newell
    // election the same way — its boundary wraps the
    // axis, |N| ≈ 0 at wall scale, hole nesting
    // projects onto a garbage plane, and pierce rims
    // never nest (measured: the cross-drilled boss's
    // wall kept 0 inner loops and sampled inside its
    // own invisible hole). Any face whose substrate
    // carries a seam-like embedding is such a wall;
    // planar splitter faces (the tuned 3D-Newell
    // semantics the scoping protects) have no seam
    // and keep the 3D-Newell election.
    let wrapping_wall = sub.embeddings.values().any(|e| e.seam_like);
    // ISLAND-PAIR extension (PK-341): a face carrying
    // BOTH directions of a closed interior ring
    // (island splits — mutual-twin orbit pairs) routes
    // to chart roles too: the 3D-Newell election called
    // both copies "separate" on tool faces and its
    // nesting rejected the concentric inner rim on
    // winding (measured: the tube's groove walls lost
    // their holes and the fallback served a non-closed
    // body validate-clean). Planar splitter faces (the
    // tuned 3D-Newell semantics the scoping protects)
    // carry no twin-paired rings.
    let island_pair = orbits.len() >= 2
        && orbits.iter().enumerate().any(|(i, o)| {
            !o.is_empty()
                && o.iter().all(|&h| {
                    let tw = graph.half_edges[h].twin;
                    orbits
                        .iter()
                        .enumerate()
                        .any(|(j, o2)| j != i && o2.contains(&tw))
                })
        });
    // WOUND-BOUNDARY extension (PK-465): a face whose
    // largest orbit's Newell sum self-cancels (a
    // multi-turn coil strip — the tap's crest band
    // spans 4+ turns) degenerates the 3D-Newell
    // election exactly like a wrapping wall: winding
    // dots against its fragments are projection
    // noise, and the tap's above-plate per-turn quads
    // were misfiled as HOLES of the kept fragment.
    // Planar splitter faces measure ~1.0 and keep the
    // tuned election.
    // Only when some OTHER orbit shares no twin with
    // the largest: that orbit is an inner CANDIDATE
    // the Newell election would file by a winding dot
    // measured against the self-cancelling outer —
    // projection noise (the tap's per-turn crest-band
    // quads were misfiled as holes). An orbit sharing
    // twins with the largest is a face-split boundary
    // the tuned election handles without any winding
    // dot (the m6 nut's groove-wall chain pieces —
    // routing those to chart roles stranded its mouth
    // chamfer).
    // The twin test is cheap and false on most faces
    // (one orbit); the curve-sampled cancellation runs
    // only when it holds.
    let wound = {
        let largest = orbits.iter().enumerate().max_by_key(|(_, o)| o.len());
        match largest {
            Some((li, lo)) => {
                let largest_twins: popkern_math::hash::FastHashSet<usize> =
                    lo.iter().map(|&h| graph.half_edges[h].twin).collect();
                orbits.iter().enumerate().any(|(oi, o)| {
                    oi != li && !o.is_empty() && !o.iter().any(|h| largest_twins.contains(h))
                }) && walk_loop_measures::loop_newell_cancellation(graph, lo) < 0.3
            }
            None => false,
        }
    };
    if wound && popkern_core::trace::trace_enabled("boolean") {
        eprintln!("  [wound] {face_ref:?} routes to chart roles");
    }
    let chart_roles = (seam_spine || wrapping_wall || island_pair || wound).then(|| {
        let polylines = orbits
            .iter()
            .map(|o| chart_walk::orbit_polyline(&sub, graph, o))
            .collect();
        (polylines, sub.sigma, sub.u_period)
    });
    let loops = orbits;
    let view = fragment_chart::walk_view(&sub, &loops);
    if popkern_core::trace::trace_enabled("boolean") {
        eprintln!(
            "  [walk] {face_ref:?}: chart orbits {} (sigma {}) filtered {:?}",
            loops.len(),
            sub.sigma,
            sub.report.filtered
        );
    }
    if popkern_core::trace::trace_enabled("fragment-walk") {
        for (oi, o) in loops.iter().enumerate() {
            eprintln!("      [orbit-hes] {oi}:");
            for &h in o {
                let e = sub.embeddings.get(&h);
                eprintln!(
                    "        he {h} src {:?} uv {:?} -> {:?}",
                    graph.half_edges[h].source,
                    e.map(|e| e.uv[0]),
                    e.and_then(|e| e.uv.last().copied()),
                );
            }
        }
    }
    Ok(FaceLoops {
        loops,
        chart_roles,
        chart_period: sub.u_period,
        view: Some(view),
    })
}

/// The loops by the 3D Newell normal at each node.
fn by_newell(
    graph: &IntersectionGraph,
    face_ref: &FaceRef,
    he_indices: &[usize],
    face_hes: &HashSet<usize>,
    operands: &[&BRep],
    tolerance: &Tolerance,
) -> Vec<Vec<usize>> {
    let mut visited: HashSet<usize> = HashSet::default();
    let mut loops: Vec<Vec<usize>> = Vec::new();
    // A boundary edge covered by a record is not walked (see
    // `boundary_predicates::boundary_covered_by_records`).
    boundary_predicates::skip_covered(graph, he_indices, tolerance, &mut visited);
    // Start seam-like first (twin on this face: the outer "spine" that
    // connects self-loop circles), then other non-shared, then shared.
    let mut sorted_hes: Vec<usize> = he_indices.to_vec();
    sorted_hes.sort_by_key(|&idx| {
        let is_shared = matches!(
            graph.half_edges[idx].source,
            crate::merge::graph::EdgeSource::Shared { .. }
        );
        // Primary key: seam-like (0) → non-shared (1) → shared (2).
        // Secondary key: half-edge index (lower first) for deterministic
        // fragment ordering — ensures the walk starts from the same edge
        // regardless of face_edges insertion order.
        let priority = if is_shared {
            2u8
        } else {
            let twin = graph.half_edges[idx].twin;
            let twin_on_same_face = graph.half_edges[twin].face.as_ref() == Some(face_ref);
            if twin_on_same_face { 0 } else { 1 }
        };
        (priority, idx)
    });

    for &start_he in &sorted_hes {
        if visited.contains(&start_he) {
            continue;
        }
        // Skip cross-registered self-loop half-edges as starting
        // points. They appear in face_edges due to cross-registration
        // but should not form standalone loops on this face.
        let twin_he = graph.half_edges[start_he].twin;
        let is_self_loop = graph.half_edges[start_he].origin == graph.half_edges[twin_he].origin;
        if is_self_loop && graph.half_edges[start_he].face.as_ref() != Some(face_ref) {
            continue;
        }

        let mut current_loop = Vec::new();
        let mut he = start_he;

        loop {
            if visited.contains(&he) {
                break;
            }
            visited.insert(he);

            current_loop.push(he);

            // Find next half-edge around this face.
            match next_around_face(
                graph,
                he,
                face_ref,
                face_hes,
                operands,
                Some(start_he),
                &visited,
                &current_loop,
            ) {
                Some(next_he) => {
                    if popkern_core::trace::trace_enabled("fragment-walk") {
                        eprintln!("      [step] {he} -> {next_he}");
                    }
                    he = next_he;
                }
                None => break,
            }

            if he == start_he {
                break;
            }
        }

        // Accept loops of length 1 only for self-loop edges (closed
        // curves like circles), otherwise require at least 2 edges.
        let min_len = if current_loop.len() == 1 {
            let he = current_loop[0];
            let twin = graph.half_edges[he].twin;
            let start = graph.half_edges[he].origin;
            let end = graph.half_edges[twin].origin;
            if start == end { 1 } else { 2 }
        } else {
            2
        };
        // TOPOLOGICAL CLOSURE: a chain is a loop only when its
        // last half-edge ends at the seed's origin. A walk that
        // dead-ends (no onward candidate at a junction) used to
        // be pushed as a "loop" anyway — leftover cross-
        // registered directions at a breached-wall mouth formed
        // a 2-half-edge pseudo-loop (mouth arc + one vertical,
        // 27 mm from closing) that assembled into the result and
        // failed loop-closure validation. Dead-ended chains
        // bound nothing; their half-edges stay consumed so
        // seeding cannot livelock.
        let closes = current_loop.last().is_some_and(|&last| {
            let last_twin = graph.half_edges[last].twin;
            let end_node = graph.half_edges[last_twin].origin;
            let start_node = graph.half_edges[current_loop[0]].origin;
            // Half-split trims legitimately dead-end ON a face
            // boundary edge (the boundary was not split there in
            // this phase; downstream completes the cut — the
            // sheet splitter depends on these). Interior
            // dead-ends bound nothing.
            end_node == start_node || {
                let last_he = current_loop[current_loop.len() - 1];
                // Only a STRUCTURAL dead-end closes as a half-split
                // chain: no same-face departure exists at the end
                // node at all — the boundary genuinely was not
                // split there. A dead-end caused by CONSUMPTION
                // (departures exist but earlier loops claimed
                // them) is leftover residue: accepting one wired a
                // two-piece coincident-rim chain as an "inner
                // loop" with a rim-chord gap and the served body
                // failed loop closure (PK-439, flush-cap
                // prism ∪ hub).
                let structural = !graph.nodes[end_node]
                    .outgoing
                    .iter()
                    .any(|&o| o != last_twin && o != last_he && face_hes.contains(&o));
                structural && node_on_face_boundary(graph, end_node, face_hes, last_he, last_twin)
            }
        });
        if current_loop.len() >= min_len && closes {
            loops.push(current_loop);
        } else if !closes && popkern_core::trace::trace_enabled("fragment-walk") {
            eprintln!(
                "      [drop-open-chain] {} hes from he {}",
                current_loop.len(),
                current_loop.first().copied().unwrap_or(usize::MAX)
            );
        }
    }
    loops
}
