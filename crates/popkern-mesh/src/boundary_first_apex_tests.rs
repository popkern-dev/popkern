use super::*;
use popkern_core::geometry::Vec3;
use popkern_core::topology::EdgeHandle;

/// A cone wall whose rim comes down beside the apex and up again, the rim's
/// first sample between the two sides: the cut to the apex runs down from
/// the low point, crossing neither. Recorded failing state: from the first
/// sample it crossed one (corpus PC-K 5160).
#[test]
fn the_cut_to_the_apex_crosses_no_side_of_the_ring() {
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        half_angle: 0.4,
    };
    let tau = std::f64::consts::TAU;
    let mut uv = vec![(0.068, 0.5)];
    uv.extend((1..=20).map(|k| (0.07 + (tau - 0.01) * f64::from(k) / 20.0, 0.5)));
    // Down to a corner beside the apex, and up nearly along the cut.
    uv.extend([(tau + 0.071, 0.137), (tau, 1e-4), (tau + 0.0675, 0.137)]);
    let ring = BoundaryRing {
        pos: uv.iter().map(|&(u, v)| cone.point_at(u, v)).collect(),
        sources: vec![(EdgeHandle::default(), 0.0, 1.0); uv.len()],
        uv,
    };
    let cap = close_round_apex(&ring, tau, &cone, 1e-2).expect("a cap");
    let side = |a: (f64, f64), b: (f64, f64), c: (f64, f64)| {
        (b.0 - a.0) * (c.1 - a.1) - (c.0 - a.0) * (b.1 - a.1)
    };
    let n = cap.uv.len();
    let at = |i: usize| (cap.uv[i % n], cap.uv[(i + 1) % n]);
    for i in 0..n {
        for j in i + 1..n {
            let ((a, b), (c, d)) = (at(i), at(j));
            let crossed =
                side(a, b, c) * side(a, b, d) < -1e-15 && side(c, d, a) * side(c, d, b) < -1e-15;
            assert!(!crossed, "{a:?}-{b:?} crosses {c:?}-{d:?}");
        }
    }
    assert_eq!(cap.uv.len(), cap.pos.len());
    assert_eq!(cap.uv.len(), cap.sources.len());
}
