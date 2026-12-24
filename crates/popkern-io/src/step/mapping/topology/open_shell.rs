use popkern_math::hash::FastHashSet as HashSet;

use popkern_core::constructors::BRepBuilder;
use popkern_core::topology::HalfEdgeHandle;

pub(super) fn normalize_open_shell_boundaries(builder: &mut BRepBuilder) {
    let used_half_edges: HashSet<HalfEdgeHandle> = builder
        .brep()
        .half_edges
        .iter()
        .filter_map(|(handle, half_edge)| (half_edge.loop_ != Default::default()).then_some(handle))
        .collect();

    let mut removals = Vec::new();
    for (edge, edge_data) in &builder.brep().edges {
        let first = edge_data.half_edge;
        let Some(second) = builder.brep().half_edges[first].mate() else {
            continue;
        };
        let first_used = used_half_edges.contains(&first);
        let second_used = used_half_edges.contains(&second);
        match (first_used, second_used) {
            (true, false) => removals.push((edge, first, second, false)),
            (false, true) => removals.push((edge, second, first, true)),
            _ => {}
        }
    }

    for (edge, surviving_half_edge, removed_half_edge, surviving_was_reverse) in removals {
        builder.brep_mut().set_edge_fin(edge, surviving_half_edge);
        if surviving_was_reverse
            && let Some(curve) = builder
                .brep_mut()
                .edge_mut(edge)
                .and_then(|e| e.curve.as_mut())
        {
            std::mem::swap(&mut curve.t_start, &mut curve.t_end);
        }
        builder.brep_mut().clear_fin_mate(surviving_half_edge);
        let removed_origin = builder.brep().half_edges[removed_half_edge].origin;
        if builder.brep().vertices[removed_origin].outgoing == removed_half_edge
            && let Some(replacement) = builder
                .brep()
                .half_edges
                .iter()
                .find(|(handle, half_edge)| {
                    *handle != removed_half_edge && half_edge.origin == removed_origin
                })
                .map(|(handle, _)| handle)
        {
            builder
                .brep_mut()
                .set_vertex_outgoing(removed_origin, replacement);
        }
        builder
            .brep_mut()
            .remove_half_edge_reanchored(removed_half_edge);
    }
}
