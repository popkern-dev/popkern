//! Which of two disagreeing three-body answers is wrong: the volume
//! counted on sample points, each inside or outside the operands' own
//! meshes, which no boolean made.

use popkern_core::geometry::Point3;
use popkern_core::topology::BRep;
use popkern_mesh::{TessellationOptions, TriMesh, tessellate};

use super::mesh_side::MeshSide;
use super::rng::Rng;

/// Points counted: the count's own spread is under half a percent of the
/// box holding the operands.
const POINTS: usize = 40_000;

/// The volume where `keep` holds of the three bodies' insides, with the
/// count's spread (one standard deviation); `None` where one of them does
/// not mesh.
pub fn counted_volume(bodies: [&BRep; 3], keep: impl Fn([bool; 3]) -> bool) -> Option<(f64, f64)> {
    let meshes: Vec<TriMesh> = bodies
        .iter()
        .map(|b| tessellate(b, &TessellationOptions::display_of(b)).ok())
        .collect::<Option<_>>()?;
    let sides: Vec<MeshSide> = meshes.iter().map(MeshSide::new).collect();
    let (mut lo, mut hi) = super::distance::mesh_box(&meshes[0]);
    for m in &meshes[1..] {
        let (l, h) = super::distance::mesh_box(m);
        lo = Point3::new(lo.x.min(l.x), lo.y.min(l.y), lo.z.min(l.z));
        hi = Point3::new(hi.x.max(h.x), hi.y.max(h.y), hi.z.max(h.z));
    }
    let mut rng = Rng::new(1, 0, 0);
    let held = (0..POINTS)
        .filter(|_| {
            let p = Point3::new(
                rng.range(lo.x, hi.x),
                rng.range(lo.y, hi.y),
                rng.range(lo.z, hi.z),
            );
            keep([0, 1, 2].map(|k| sides[k].inside(p)))
        })
        .count();
    let whole = (hi.x - lo.x) * (hi.y - lo.y) * (hi.z - lo.z);
    let share = held as f64 / POINTS as f64;
    let spread = (share * (1.0 - share) / POINTS as f64).sqrt();
    Some((share * whole, spread * whole))
}
