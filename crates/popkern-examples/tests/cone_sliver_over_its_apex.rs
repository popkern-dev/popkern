//! A box over one generator of a cone, by a sliver: the box's face stands a
//! little inside the generator, so it cuts the cone in a parabola whose
//! vertex turns round the cone's point within the sliver's own depth.
//!
//! Recorded failing states (PK-1428, PC-K 10100090): the cone's face meshed
//! on a grid, the sliver 0.098 for 3e-9 and the union's volume short by a
//! tenth, its material side read off that mesh; the parabola's end dragged
//! 1.6e-6 on to the cone's seam, a body served with its curve 8e-6 off the
//! cone or the boolean declined; the parabola's image on the cone's chart
//! 5e-4 off it, its end 2e-6 from the point given another azimuth.

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;
use popkern_measure::body_volume;
use popkern_mesh::{TessellationOptions, tessellate};

const CHORD: f64 = 1.0e-3;

fn mesh_volume(brep: &BRep) -> f64 {
    let options = TessellationOptions {
        chord_height: CHORD,
        ..Default::default()
    };
    let mesh = tessellate(brep, &options).expect("mesh");
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.vertices[i].position);
            a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                + a.z * (b.x * c.y - b.y * c.x)
        })
        .sum::<f64>()
        / 6.0
}

/// A cone 2 high of radius 1, turned `spin` about its axis and tilted until
/// a generator hangs from its point (0, 0, 1) down `x = 0`, the cone behind
/// it.
fn cone(spin: f64) -> BRep {
    [
        Transform3::rotation_z(spin),
        Transform3::translation(0.0, 0.0, -2.0),
        Transform3::rotation_y(0.5_f64.atan()),
        Transform3::translation(0.0, 0.0, 1.0),
    ]
    .iter()
    .try_fold(BRep::cone(1.0, 2.0).expect("cone"), |c, t| c.transform(t))
    .expect("placed cone")
}

/// A box 4 wide in front of `x = -depth`.
fn slab(depth: f64) -> BRep {
    [
        Transform3::translation(0.0, -0.5, -0.5),
        Transform3::scale_uniform(4.0),
        Transform3::translation(-depth, 0.0, 0.0),
    ]
    .iter()
    .try_fold(BRep::unit_cube().expect("cube"), |c, t| c.transform(t))
    .expect("placed box")
}

fn assert_placed(spin: f64, depth: f64) {
    let (cone, slab) = (cone(spin), slab(depth));
    let at = format!("spin {spin}, depth {depth:e}");
    let made = |op| {
        let body = boolean(op, slab.clone(), cone.clone());
        let body = body.unwrap_or_else(|e| panic!("{at}: {op:?} {e}"));
        // The parabola stays on the cone, its chart images on it, and its
        // ends on its vertices.
        for e in body.tolerant_entities() {
            assert!(e.stamp < 2.0e-8, "{at}: {op:?} {e:?}");
        }
        let volume = body_volume(&body).expect("volume");
        let meshed = mesh_volume(&body);
        assert!(
            (meshed - volume).abs() < 5.0 * CHORD,
            "{at}: {op:?} meshed {meshed} for {volume}"
        );
        volume
    };
    let common = made(BoolOperation::Intersection);
    let union = made(BoolOperation::Union);
    let rest = made(BoolOperation::Subtraction);
    // The section `x` deep is the parabola y^2 = x s, over the generator's
    // length 5^(1/2).
    let sliver = 8.0 / 9.0 * (depth * 5.0_f64.sqrt()).powf(1.5);
    assert!(
        (common - sliver).abs() < 0.01 * sliver + 1.0e-12,
        "{at}: {common:e} for {sliver:e}"
    );
    let whole = 2.0 * std::f64::consts::PI / 3.0;
    assert!((union - (64.0 + whole - common)).abs() < 1.0e-9, "{at}");
    assert!((rest - (64.0 - common)).abs() < 1.0e-9, "{at}");
}

/// The cone's seam beside the generator, and either way round from it.
#[test]
fn a_box_over_a_generator_of_a_cone() {
    for spin in [0.0, 0.7, 3.0] {
        for depth in [2.0e-8, 1.0e-6, 1.0e-4, 1.0e-2] {
            assert_placed(spin, depth);
        }
    }
}
