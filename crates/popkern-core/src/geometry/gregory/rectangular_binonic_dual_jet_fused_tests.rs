use super::*;
use crate::geometry::gregory::RectangularGregoryBiNonic;

/// A curved patch with all four corners activated and claim pairs that
/// differ, so every blended cell contributes its own derivative.
fn patch() -> RectangularGregoryBiNonicDualJet {
    let mut grid = [[Point3::new(0.0, 0.0, 0.0); 10]; 10];
    for (i, row) in grid.iter_mut().enumerate() {
        for (j, p) in row.iter_mut().enumerate() {
            let (x, y) = (i as f64 / 9.0, j as f64 / 9.0);
            *p = Point3::new(x + 0.05 * y * y, y, 0.4 * x * y - 0.2 * x * x + 0.1 * y);
        }
    }
    let mut out = RectangularGregoryBiNonicDualJet::from_plain(&RectangularGregoryBiNonic { grid });
    for corner in 0..4 {
        out.activate_corner(corner);
        if let Some(b) = out.corners[corner].as_mut() {
            let k = 1.0 + corner as f64;
            let nudge = Vec3::new(0.01 * k, -0.015, 0.02 * k);
            b.cell_11.1 = b.cell_11.0 + nudge;
            b.cell_12.0 = b.cell_12.1 - nudge;
            b.cell_21.1 = b.cell_21.0 + nudge * 0.5;
            b.cell_22.0 = b.cell_22.1 + nudge * 0.25;
        }
    }
    out
}

#[test]
fn one_pass_equals_each_call_bit_for_bit() {
    let p = patch();
    let params: Vec<f64> = (0..=40)
        .map(|k| k as f64 / 40.0)
        .chain([1e-9, 0.5 + 1e-13, 1.0 - 1e-9])
        .collect();
    let bits = |v: (f64, f64, f64)| (v.0.to_bits(), v.1.to_bits(), v.2.to_bits());
    for &u in &params {
        for &v in &params {
            let (point, du, dv) = p.point_and_first_partials(u, v);
            let (a, b, c) = (p.point_at(u, v), p.partial_u(u, v), p.partial_v(u, v));
            assert_eq!(
                bits((point.x, point.y, point.z)),
                bits((a.x, a.y, a.z)),
                "point at ({u}, {v})"
            );
            assert_eq!(
                bits((du.x, du.y, du.z)),
                bits((b.x, b.y, b.z)),
                "S_u at ({u}, {v})"
            );
            assert_eq!(
                bits((dv.x, dv.y, dv.z)),
                bits((c.x, c.y, c.z)),
                "S_v at ({u}, {v})"
            );
        }
    }
}
