//! Synthesized export pcurves run their half-edge's way.

use super::*;

/// Each closed rim's half-edges, synthesized as for a missing trim: the
/// rim's second one was written running the first's way (PK-1424).
#[test]
fn a_rims_export_pcurve_runs_its_own_half_edges_way() {
    let cylinder = BRep::cylinder(1.0, 2.0).unwrap();
    let mut rims = 0;
    for (fin, data) in &cylinder.half_edges {
        if cylinder.fin_end(fin) != Some(data.origin) {
            continue;
        }
        rims += 1;
        let face = cylinder.loops[data.loop_].face;
        let surface = &cylinder.faces[face].surface.as_ref().unwrap().geometry;
        let quarter = |p: &Pcurve| {
            let (a, b) = p.parameter_range();
            let uv = p.point_at(a + 0.25 * (b - a));
            surface.point_at(uv.x, uv.y)
        };
        let made = synthesize_half_edge_pcurve_ungated(&cylinder, data.edge, fin, surface)
            .expect("projects");
        let gap = quarter(&made).distance_to(&quarter(data.pcurve.as_ref().unwrap()));
        assert!(gap < 1e-2, "{fin:?}: a quarter along {gap} apart");
    }
    assert_eq!(rims, 4);
}
