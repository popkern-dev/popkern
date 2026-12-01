use super::super::{Other, patches_apart, window_patches};
use super::exact_form;
use popkern_core::geometry::gregory::{
    GregoryPatch, RectangularGregoryBiNonic, RectangularGregoryBiNonicDualJet,
};
use popkern_core::geometry::surface::SurfaceEval;
use popkern_core::geometry::{Point3, Vec3};

/// A curved bi-nonic corner piece lifted `lift` along z, its corner at
/// the parameter origin activated with claim pairs that differ by up to
/// 0.04 (the setback fan's corner piece: two strips agreeing only to
/// second order there).
fn corner_piece(lift: f64) -> GregoryPatch {
    let mut grid = [[Point3::new(0.0, 0.0, 0.0); 10]; 10];
    for (i, row) in grid.iter_mut().enumerate() {
        for (j, p) in row.iter_mut().enumerate() {
            let (x, y) = (i as f64 / 9.0, j as f64 / 9.0);
            *p = Point3::new(x, y, 0.3 * (x * x - 0.5 * y * y + x * y) + lift);
        }
    }
    let mut patch =
        RectangularGregoryBiNonicDualJet::from_plain(&RectangularGregoryBiNonic { grid });
    patch.activate_corner(0);
    if let Some(block) = patch.corners[0].as_mut() {
        let nudge = Vec3::new(0.01, -0.02, 0.04);
        block.cell_11.1 = block.cell_11.0 + nudge;
        block.cell_12.1 = block.cell_12.0 - nudge;
        block.cell_22.0 = block.cell_22.1 + nudge * 0.5;
    }
    GregoryPatch::RectangularBiNonicDualJet(Box::new(patch))
}

#[test]
fn the_exact_form_is_the_gregory_patch_and_its_patches_hold_it() {
    let g = corner_piece(0.0);
    let exact = exact_form(&g).expect("a rectangular patch has an exact form");
    let patches = window_patches(&exact, &((0.0, 1.0), (0.0, 1.0))).expect("patches");
    let mut worst: f64 = 0.0;
    for a in 0..=24 {
        for b in 0..=24 {
            let (u, v) = (a as f64 / 24.0, b as f64 / 24.0);
            let p = g.point_at(u, v);
            worst = worst.max(p.distance_to(&exact.point_at(u, v)));
            assert!(
                patches.iter().any(|s| {
                    let (lo, hi) = (s.bx.min, s.bx.max);
                    let e = 1e-12;
                    p.x >= lo.x - e
                        && p.y >= lo.y - e
                        && p.z >= lo.z - e
                        && p.x <= hi.x + e
                        && p.y <= hi.y + e
                        && p.z <= hi.z + e
                }),
                "({u}, {v}) at {p:?} lies outside every patch box"
            );
        }
    }
    assert!(
        worst < 1e-9,
        "the exact form strays {worst:e} from the patch"
    );
}

#[test]
fn gregory_patches_prove_two_corner_pieces_apart() {
    // Two corner pieces 0.02 apart: their patches are cleared at the
    // band, and a pair 1e-7 apart is not (the clear is a bound, never a
    // guess). Without patches every such pair went to the search
    // (PK-1284: 104 pairs of one G2 block, 70 s a boolean).
    let held = |lift: f64| {
        let exact = exact_form(&corner_piece(lift)).expect("an exact form");
        window_patches(&exact, &((0.0, 1.0), (0.0, 1.0))).expect("patches")
    };
    let (a, b, touching) = (held(0.0), held(0.02), held(1e-7));
    assert!(patches_apart(&a, &Other::Patches(&b), 1e-6));
    assert!(!patches_apart(&a, &Other::Patches(&touching), 1e-6));
}

#[test]
fn a_triangular_or_split_twist_patch_has_no_exact_form_here() {
    let plain = RectangularGregoryBiNonic {
        grid: [[Point3::new(0.0, 0.0, 0.0); 10]; 10],
    };
    let mut twist =
        popkern_core::geometry::gregory::RectangularGregoryBiNonicDualTwist::from_plain(&plain);
    twist.inner_cps[0].1 = Point3::new(0.0, 0.0, 0.1);
    assert!(exact_form(&GregoryPatch::RectangularBiNonicDualTwist(Box::new(twist))).is_none());
}
