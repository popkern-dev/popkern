//! PK-1458: a slot wall lying on a grid plane does not weld the slot.
//! The wall was handed to the cell above the plane whatever side its
//! material was on; when the slot's other wall crossed that cell, the
//! two bodies shared its dofs.

use super::assemble::FaceMechanics;
use super::*;
use crate::element::vector_boundary::PieceSupport;
use crate::mesh_test_helpers::{extrude_faces, model_of};
use crate::moments::Splitting;

const H: f64 = 0.25;
/// Under a cell, so one cell holds the wall on its plane and the slot's
/// other wall inside.
const WIDTH: f64 = 0.0846875;

/// A rigid placement of the plate: rotations that keep it on the grid's
/// axes, with the slot's near wall facing up or down an axis.
type Place = fn([f64; 3]) -> [f64; 3];

const PLACES: [(&str, Place); 6] = [
    ("+y", |p| p),
    ("-y", |p| [p[0], 4.0 - p[1], 1.0 - p[2]]),
    ("+z", |p| [p[2], p[0], p[1]]),
    ("-z", |p| [1.0 - p[2], p[0], 4.0 - p[1]]),
    ("+x", |p| [p[1], p[2], p[0]]),
    ("-x", |p| [4.0 - p[1], 1.0 - p[2], p[0]]),
];

/// A 6 × 4 × 1 plate with a slot from x = 1 to the edge between y = `y1`
/// and `y2`, mapped by `place`. Faces: 2 the bottom (y = 0), 3 the lower
/// block's top and the slot's root, 4 the upper block's underside, 5
/// other sides, 6 the top (y = 4).
fn slotted(y1: f64, y2: f64, place: Place) -> crate::model::AnalysisModel {
    let outline = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, y1],
        [1.0, y1],
        [1.0, y2],
        [6.0, y2],
        [6.0, 4.0],
        [0.0, 4.0],
    ];
    let tris = [
        [0, 1, 2],
        [0, 2, 3],
        [0, 3, 4],
        [0, 4, 7],
        [4, 5, 6],
        [4, 6, 7],
    ];
    let mut mesh = extrude_faces(&outline, &tris, 0.0, 1.0, &[2, 5, 3, 3, 4, 5, 6, 5]);
    mesh.exact_volume = Some(24.0 - 5.0 * (y2 - y1));
    for v in &mut mesh.vertices {
        *v = place(*v);
    }
    model_of(mesh, 7)
}

fn options() -> AnalysisOptions {
    AnalysisOptions {
        target_cell_size: Some(H),
        max_active_cells: 400_000,
        coarsest_dofs: 600,
        cg_max_iters: 600,
        cg_rel_tol: 1e-10,
        ..AnalysisOptions::default()
    }
}

fn solve(
    model: &crate::model::AnalysisModel,
    faces: Vec<FaceMechanics>,
    split: Splitting,
) -> StructuralResult {
    let problem = ElasticProblem {
        youngs: 1.0,
        poisson: 0.3,
        faces,
    };
    solve_elastic_with(
        model,
        &problem,
        &options(),
        crate::recover::Fallback::InCell,
        None,
        split,
    )
    .unwrap_or_else(|e| panic!("{e}"))
}

/// The block below the slot pulled away from the clamped top: its mean
/// displacement along the pull over its bottom face's vertices, and at
/// its tip on the slot's wall.
fn sag(y1: f64, place: Place, split: Splitting) -> [f64; 2] {
    let o = place([0.0; 3]);
    let pull = place([0.0, -1e-3, 0.0]);
    let pull = [0, 1, 2].map(|a| pull[a] - o[a]);
    let mut faces = vec![FaceMechanics::Free; 7];
    faces[6] = FaceMechanics::Support(PieceSupport::Fixed {
        u0: [0.0; 3],
        gradient: [[0.0; 3]; 3],
    });
    faces[2] = FaceMechanics::Traction(pull);
    let model = slotted(y1, y1 + WIDTH, place);
    let r = solve(&model, faces, split);
    let along = |u: [f64; 3]| (0..3).map(|a| u[a] * pull[a]).sum::<f64>() / 1e-3;
    let xs = [1.5, 2.5, 3.5, 4.5];
    let mean = xs
        .iter()
        .map(|&x| {
            let u = r
                .field
                .displacement_at(place([x, 0.05, 0.5]))
                .unwrap_or_else(|e| panic!("{e}"))
                .unwrap_or_else(|| panic!("outside"));
            along(u)
        })
        .sum::<f64>()
        / xs.len() as f64;
    // The display vertices at the block's tip, on the wall itself.
    let tip = place([6.0, y1, 0.0]);
    let at = model.solids[0]
        .vertices
        .iter()
        .position(|v| (0..3).all(|a| (v[a] - tip[a]).abs() < 1e-9))
        .unwrap_or_else(|| panic!("no tip vertex"));
    [mean, along(r.vertex_displacement[0][at])]
}

/// Measured: the block with its wall on the plane sags as with the wall
/// 0.05 below it, to 0.3%, whichever way the wall faces and however far
/// off the plane rounding leaves it. Before, 0.0080 of it for every
/// placement here but a wall just below the plane facing up. The welded
/// control shows the plate can tell.
#[test]
fn a_slot_wall_on_a_grid_plane_does_not_weld() {
    let on_plane = 2.25;
    for (name, place) in PLACES {
        let reference = sag(on_plane - 0.05, place, Splitting::Exact);
        for off in [
            0.0, 4.5e-16, -4.5e-16, 1e-10, -1e-10, 1e-7, -1e-7, 6e-7, -6e-7,
        ] {
            let got = sag(on_plane + off, place, Splitting::Exact);
            for (g, r) in got.iter().zip(&reference) {
                let ratio = g / r;
                assert!((ratio - 1.0).abs() <= 0.01, "{name} {off:e}: {ratio}");
            }
        }
        let welded = sag(on_plane, place, Splitting::Welded)[0] / reference[0];
        assert!(welded < 0.05, "{name}: welded {welded}");
    }
}

/// LF1 on the same plates: a linear displacement held on every face is
/// exact at every vertex, those on the wall read from their own side.
#[test]
fn a_linear_displacement_is_exact_with_a_wall_on_a_grid_plane() {
    let g = [[1e-3, 2e-3, 0.0], [-1e-3, 5e-4, 1e-3], [0.0, 1e-3, -2e-3]];
    let exact = |p: &[f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| (0..3).map(|j| g[i][j] * p[j]).sum::<f64>())
    };
    for (name, place) in PLACES {
        for off in [0.0, 1e-7, -1e-7] {
            let y1 = 2.25 + off;
            let model = slotted(y1, y1 + WIDTH, place);
            let support = FaceMechanics::Support(PieceSupport::Fixed {
                u0: [0.0; 3],
                gradient: g,
            });
            let r = solve(&model, vec![support; 7], Splitting::Exact);
            assert_eq!(r.report.split_cells_lattice_moments, 0, "{name} {off:e}");
            let worst = model.solids[0]
                .vertices
                .iter()
                .zip(&r.vertex_displacement[0])
                .flat_map(|(p, u)| {
                    let e = exact(p);
                    (0..3).map(move |i| (u[i] - e[i]).abs())
                })
                .fold(0.0, f64::max);
            assert!(worst <= 1e-8 * 1.2e-2, "{name} {off:e}: {worst:e}");
        }
    }
}
