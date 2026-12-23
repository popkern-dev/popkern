//! Generated scenes and the kernel's size box: a scene drawn past it runs
//! as the part 2^k smaller, under the covariance probe (FD3 S5).

use popkern_core::geometry::Transform3;
use popkern_core::resolution::{LINEAR, SIZE_BOX_HALF, linear, with_scale};

use super::judge::Verdict;
use super::operand::operand;
use super::scene::{Scene, from_matrix};

impl Scene {
    /// The least power of two the size box and the resolution must grow
    /// by for the box to hold this scene (none or less when it is inside).
    /// Scenes stored before the box were drawn at a thousand units; a
    /// body kilometres across is refused at the resolution, so such a
    /// scene is read as the part 2^k smaller it is a copy of (FD3 S5).
    pub fn box_exponent(&self) -> i32 {
        let a = operand(self.cell.a, self.variant_a);
        let b = operand(self.cell.b, self.variant_b);
        let s = from_matrix(self.scene);
        let pb = from_matrix(self.place_b).compose(&Transform3::scale_uniform(self.b_scale));
        let mut bodies = vec![(a, s), (b, s.compose(&pb))];
        if let Some(third) = &self.third {
            let place = s
                .compose(&from_matrix(third.place))
                .compose(&Transform3::scale_uniform(third.scale));
            bodies.push((operand(self.cell.a, third.variant), place));
        }
        let reach = bodies
            .iter()
            .flat_map(|(op, t)| {
                op.mesh.vertices.iter().map(|v| {
                    let p = t.apply_point(&v.position);
                    p.x.abs().max(p.y.abs()).max(p.z.abs())
                })
            })
            .fold(0.0_f64, f64::max);
        // A mesh lies a chord inside its body.
        (1.05 * reach / SIZE_BOX_HALF).log2().ceil() as i32
    }

    /// The scene as a probe of `probe` reads it, drawn at `drawn`: its
    /// gap is a length, so its offset in tolerances shrinks as the
    /// resolution grows (a ball two tolerances off a rod, read at eight
    /// times the resolution, touches it).
    pub fn read_at(&self, drawn: i32, probe: i32) -> Scene {
        let mut scene = self.clone();
        scene.offset *= 2.0_f64.powi(drawn - probe);
        scene
    }
}

/// `judge` with the size box holding the scene ([`Scene::box_exponent`]).
/// A replay already probing at that scale or a larger one runs as it is.
pub fn in_box(scene: &Scene, judge: impl FnOnce(&Scene) -> Verdict) -> Verdict {
    let current = (linear() / LINEAR).log2().round() as i32;
    let needed = scene.box_exponent();
    if needed > current {
        let read = scene.read_at(current, needed);
        with_scale(needed, || judge(&read))
    } else {
        judge(scene)
    }
}
