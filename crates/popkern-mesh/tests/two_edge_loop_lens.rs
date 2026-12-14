//! Faces bounded by two edges whose bow is under the chord height: each
//! edge sampled to its two ends, the loop's ring was one segment out and
//! back, which bounds nothing, and the face meshed on no rung (generated
//! corpus YR-V 4621, PK-1400).

use std::collections::HashMap;

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

/// A cube's edge `depth` deep in the unit ball beside its pole.
#[test]
fn an_edge_just_inside_a_ball_meshes_its_lens() {
    let tol = Tolerance::default();
    for depth in [2e-5, 1e-4, 1e-3] {
        // The cube's edge along y, its wedge opening up, then the touch
        // turned 0.2 off the ball's pole.
        let cube = BRep::unit_cube(tol)
            .unwrap()
            .transform(&Transform3::translation(0.0, -0.5, 0.0))
            .unwrap()
            .transform(&Transform3::rotation_y(-std::f64::consts::FRAC_PI_4))
            .unwrap()
            .transform(&Transform3::translation(0.0, 0.0, 1.0 - depth))
            .unwrap()
            .transform(&Transform3::rotation_x(0.2))
            .unwrap();
        let ball = BRep::sphere(1.0, tol).unwrap();
        let lens = boolean(BoolOperation::Intersection, ball, cube, tol, None)
            .unwrap_or_else(|e| panic!("depth {depth}: {e}"));
        assert_eq!(lens.faces.len(), 3, "depth {depth}");
        let options = popkern_mesh::TessellationOptions {
            chord_height: 1e-2,
            ..Default::default()
        };
        let mesh = popkern_mesh::tessellate(&lens, &options)
            .unwrap_or_else(|e| panic!("depth {depth}: {e}"));
        let key = |i: usize| {
            let p = mesh.vertices[i].position;
            [p.x, p.y, p.z].map(|x| (x * 1e10).round() as i64)
        };
        let mut uses: HashMap<_, i32> = HashMap::new();
        let mut six = 0.0;
        for t in &mesh.triangles {
            let [a, b, c] = t.map(|i| mesh.vertices[i].position - mesh.vertices[0].position);
            six += a.dot(&b.cross(&c));
            for k in 0..3 {
                let (p, q) = (key(t[k]), key(t[(k + 1) % 3]));
                *uses.entry((p.min(q), p.max(q))).or_default() += if p < q { 1 } else { -1 };
            }
        }
        assert!(
            uses.values().all(|&n| n == 0),
            "depth {depth}: {} open edge(s)",
            uses.values().filter(|n| **n != 0).count()
        );
        // A right-angled wedge h(y) = depth - y²/2 deep holds h² of section.
        let exact = depth * depth * (2.0 * depth).sqrt() * 16.0 / 15.0;
        let volume = six / 6.0;
        assert!(
            volume > 0.4 * exact && volume < 1.05 * exact,
            "depth {depth}: {volume:.3e} for {exact:.3e}"
        );
    }
}
