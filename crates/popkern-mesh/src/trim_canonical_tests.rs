use super::*;
use popkern_core::geometry::Vec3;

/// A cylinder's two caps, each one closed rim without a pcurve: the rims'
/// stations fit either way round, and both caps were walked along the
/// curve, one of them inside out.
#[test]
fn a_closed_rim_without_a_pcurve_is_walked_the_way_its_face_runs() {
    let mut body = BRep::cylinder(0.01, 0.02).unwrap();
    let options = crate::TessellationOptions::default();
    let samples = crate::boundary_first::sample_edges(&body, &options, None);
    let caps: Vec<_> = body
        .faces
        .iter()
        .filter_map(|(_, f)| match &f.surface.as_ref()?.geometry {
            SurfaceGeometry::Plane { .. } => Some((f.outer_loop, f.surface.clone()?)),
            _ => None,
        })
        .collect();
    assert_eq!(caps.len(), 2);
    for (l, surface) in caps {
        let fin = body.loops[l].half_edge;
        assert_eq!(body.half_edges[fin].next, fin, "one closed rim");
        body.set_fin_pcurve(fin, None);
        let (_, points) =
            sample_loop_canonical(&body, l, &surface.geometry, &samples, options.chord_height)
                .expect("sampled");
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        for w in points.windows(2) {
            area = area + (w[0] - points[0]).cross(&(w[1] - points[0]));
        }
        let normal = surface.geometry.normal_at(0.0, 0.0);
        assert_eq!(area.dot(&normal) > 0.0, surface.orientation);
    }
}
