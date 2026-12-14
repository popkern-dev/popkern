//! Where a sphere's chart axis goes for one patch of it: the poles, where
//! the chart collapses, and the seam kept off the patch.

use popkern_math::PortableMath;

use crate::geometry::Vec3;

/// How near a chart pole may come to the cap before another axis is
/// looked for.
const POLE_MARGIN_DEG: f64 = 10.0;

/// The chart axis of a sphere for a cap whose corners lie in directions
/// `corners` (in loop order) from the centre, its middle `toward`,
/// reaching `reach` (radians) from it: +Z when both of its poles stay
/// clear of the cap by a margin, else perpendicular to `toward` (a +Z
/// chart put a pole ON one rim of each tetrahedron corner: that rim's
/// chart image jumps at the pole and its pcurve sat 8.5e-3 off), turned
/// about `toward` so the chart's u seam (its `e1` direction) lies
/// behind the cap. A cap can reach past 90 degrees from its middle (the base
/// corners of a flat pyramid), so the perpendicular alone keeps no pole
/// out of it: of the turns, only those whose poles clear the cap by the
/// margin, or by the most any does, are taken (PK-1395: with a pole
/// inside, the boundary read as enclosing the rest of the ball, and the
/// body was served 0.6% low).
pub fn sphere_axis_clear_of(corners: &[Vec3], toward: Vec3, reach: f64) -> Vec3 {
    let Some(d) = toward.normalized() else {
        return Vec3::Z;
    };
    let margin = POLE_MARGIN_DEG.to_radians();
    let to_axis =
        d.z.clamp(-1.0, 1.0)
            .pacos()
            .min((-d.z).clamp(-1.0, 1.0).pacos());
    if to_axis > reach + margin {
        return Vec3::Z;
    }
    let (p, q) = crate::geometry::analytic_surfaces::orthonormal_basis(d);
    let turns: Vec<(f64, Vec3)> = (0..64)
        .map(|k| {
            let angle = std::f64::consts::TAU * f64::from(k) / 64.0;
            let axis = p * angle.pcos() + q * angle.psin();
            let clear = cap_clearance(corners, d, axis).min(cap_clearance(corners, d, -axis));
            (clear, axis)
        })
        .collect();
    let most = turns.iter().map(|t| t.0).fold(0.0, f64::max);
    let mut best = (f64::INFINITY, Vec3::Z);
    for (_, axis) in turns.iter().filter(|t| t.0 >= most.min(margin)) {
        let (e1, _) = crate::geometry::analytic_surfaces::orthonormal_basis(*axis);
        let facing = e1.dot(&d);
        if facing < best.0 {
            best = (facing, *axis);
        }
    }
    best.1
}

/// The angle from `pole` to the spherical polygon with corners
/// `corners`, its sides great arcs and `middle` inside it; 0 inside.
fn cap_clearance(corners: &[Vec3], middle: Vec3, pole: Vec3) -> f64 {
    let n = corners.len();
    let mut inside = true;
    let mut nearest = f64::INFINITY;
    for k in 0..n {
        let (a, b) = (corners[k], corners[(k + 1) % n]);
        nearest = nearest.min(a.dot(&pole).clamp(-1.0, 1.0).pacos());
        let Some(side) = a.cross(&b).normalized() else {
            continue;
        };
        let side = if side.dot(&middle) < 0.0 { -side } else { side };
        let height = side.dot(&pole);
        inside &= height >= 0.0;
        // The foot on the side's great circle, when it falls on the arc.
        let foot = pole - side * height;
        let along = a.cross(&b);
        if a.cross(&foot).dot(&along) >= 0.0 && foot.cross(&b).dot(&along) >= 0.0 {
            nearest = nearest.min(height.abs().clamp(0.0, 1.0).pasin());
        }
    }
    if inside { 0.0 } else { nearest }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z).normalized().unwrap()
    }

    /// The feet of the ball at a base corner of a pyramid 20 x 12 and 4
    /// high: on the base and on two faces sloping 34 and 22 degrees.
    #[test]
    fn a_cap_wider_than_a_hemispheres_middle_keeps_the_poles_out() {
        for (x, y) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            let corners = [
                Vec3::new(0.0, 0.0, -1.0),
                unit(4.0 * x, 0.0, 10.0),
                unit(0.0, 4.0 * y, 6.0),
            ];
            let toward = corners[0] + corners[1] + corners[2];
            let middle = toward.normalized().unwrap();
            let reach = corners
                .iter()
                .map(|c| c.dot(&middle).pacos())
                .fold(0.0, f64::max);
            assert!(reach > std::f64::consts::FRAC_PI_2 - 0.2, "reach {reach}");
            let axis = sphere_axis_clear_of(&corners, toward, reach);
            for pole in [axis, -axis] {
                let clear = cap_clearance(&corners, middle, pole).to_degrees();
                assert!(clear >= POLE_MARGIN_DEG, "pole {pole:?} clears by {clear}");
            }
        }
    }

    #[test]
    fn clearance_reads_inside_sides_and_corners() {
        let corners = [unit(1.0, 0.0, 0.0), unit(0.0, 1.0, 0.0), Vec3::Z];
        let middle = unit(1.0, 1.0, 1.0);
        let at = |p: Vec3| cap_clearance(&corners, middle, p).to_degrees();
        assert_eq!(at(middle), 0.0);
        // Thirty degrees below the side from x to y, and off the x corner.
        assert!((at(unit(0.75f64.sqrt(), 0.75f64.sqrt(), -0.5 * 2f64.sqrt())) - 30.0).abs() < 1e-9);
        assert!(
            (at(unit(1.0, -1.0, -1.0)) - unit(1.0, -1.0, -1.0).x.pacos().to_degrees()).abs() < 1e-9
        );
    }
}
