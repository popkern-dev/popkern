//! A ring's circles run through a plane, a cylinder, a cone or a ball, the two
//! standing anywhere.
//!
//! The circles round the tube are run first, and the ones about the axis
//! where those give no answer: a circle lying on the surface, or a crossing
//! run along one, spoils one family and not the other.

use super::circles::{Circles, Family};
use super::laying::Laying;
use super::level_shift::{Shift, Shifts};
use super::ring_branches::RingRoots;
use super::ring_cells::Nearness;
use super::runs::{EndKind, cut_at, joined};
use super::{SweepDeclined, TOUCH_SHARE, Window, gap};
use crate::geometry::Point3;
use crate::geometry::chart::ChartDescriptor;
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::surface_kind::SurfaceKind;
use crate::tolerance::Tolerance;
use popkern_math::periodic::angle_near;
use std::f64::consts::TAU;

/// The share of the resolution within which two branches are said to cross
/// and not to pass each other by.
const CROSS_SHARE: f64 = 0.01;

/// The circles whose level places are followed to a flat one. The equation
/// is of the second degree in either angle: it has few, and none is small.
const LEVEL_CIRCLES: usize = 48;
/// The share of a shift's width within which two places are on one circle.
const SAME_CIRCLE: f64 = 1.0e-6;

/// Every curve a ring meets a plane, a cylinder, a cone or a ball in, near both
/// windows.
pub(crate) fn sweep_ring(
    first: (&SurfaceGeometry, Window),
    second: (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
) -> Result<Vec<SurfaceSurfaceIntersection>, SweepDeclined> {
    use SurfaceKind as K;
    let (swept, other, swapped) = match (first.0.kind(), second.0.kind()) {
        (K::Torus, K::Plane | K::Cylinder | K::Cone | K::Sphere) => (first, second, false),
        (K::Plane | K::Cylinder | K::Cone | K::Sphere, K::Torus) => (second, first, true),
        (
            K::Plane
            | K::Cylinder
            | K::Cone
            | K::Sphere
            | K::Torus
            | K::Nurbs
            | K::Gregory
            | K::PolyhedralSpline,
            _,
        ) => return Err(SweepDeclined::NoRing),
    };
    if through_itself(swept.0, other.0, tolerance) {
        return Err(SweepDeclined::ThroughItself);
    }
    let run = |family: Family| {
        let circles = Circles::of(family, swept.0, other.0).ok_or(SweepDeclined::NoRing)?;
        curves(circles, swept, other, tolerance, swapped)
    };
    run(Family::RoundTheTube).or_else(|_| run(Family::AboutTheAxis))
}

fn curves(
    circles: Circles,
    swept: (&SurfaceGeometry, Window),
    other: (&SurfaceGeometry, Window),
    tolerance: &Tolerance,
    swapped: bool,
) -> Result<Vec<SurfaceSurfaceIntersection>, SweepDeclined> {
    let reach = tolerance.linear_reach();
    let (circles, touches, shifted) = touching(circles, other.0, tolerance)?;
    let circles = &circles;
    let near = Nearness {
        gap: &|p| {
            let taken = |q: &Point3| q.distance_to(&p) <= reach;
            if touches.iter().any(taken) {
                0.0
            } else {
                gap(other.0, p)
            }
        },
        same: CROSS_SHARE * tolerance.linear(),
        reach,
    };
    let (roots, mut stretches) = RingRoots::new(circles, &near)?;
    // A pole of the other surface on the ring, which it is cut at as well;
    // a cone's tip is a crossing already.
    let singular = singular_places(other.0, tolerance);
    let tips: Vec<(f64, f64)> = singular
        .iter()
        .filter(|&&p| gap(swept.0, p) <= reach)
        .map(|&p| circles.angles_of(p))
        .collect();
    let mut next_place = 2 * stretches.len();
    stretches = cut_at(stretches, &tips, 1.0e3 * reach, &roots, &mut next_place);
    for s in &mut stretches {
        for end in [&mut s.from, &mut s.to] {
            let p = circles.point(end.theta, end.root);
            if end.kind == EndKind::Cross && singular.iter().any(|q| q.distance_to(&p) <= reach) {
                end.kind = EndKind::Singular;
            }
        }
    }
    let laying = Laying {
        roots: &roots,
        swept,
        other,
        chart: &|s| circles.chart(s.theta, s.root),
        angles: &|p| {
            let (a, b) = circles.angles_of(p);
            [a, b]
        },
        keep_rows: true,
        shifted,
        tolerance,
        swapped,
    };
    let mut out = Vec::new();
    for run in joined(&stretches) {
        if let Some(curve) = laying.laid(&run)? {
            out.push(SurfaceSurfaceIntersection::Curve(Box::new(curve)));
        }
    }
    Ok(out)
}

/// `circles` with the level shifted wherever they run level with `other` within
/// the resolution of it but not on it, and the farthest it is from any such
/// place. Unshifted, the branches pass each other by there, a few microns
/// apart with less than the resolution between the surfaces (FT-V 10116236).
fn touching(
    mut circles: Circles,
    other: &SurfaceGeometry,
    tolerance: &Tolerance,
) -> Result<(Circles, Vec<Point3>, f64), SweepDeclined> {
    let flat: Vec<(f64, f64)> = (0..LEVEL_CIRCLES)
        .map(|k| TAU * k as f64 / LEVEL_CIRCLES as f64)
        .flat_map(|theta| {
            circles
                .levels(theta)
                .into_iter()
                .map(move |phi| (theta, phi))
        })
        .filter_map(|at| circles.flat_beside(at))
        .collect();
    let (least, reach) = (TOUCH_SHARE * tolerance.linear(), tolerance.linear_reach());
    let mut shifts = Shifts::default();
    let (mut places, mut widest) = (Vec::new(), 0.0_f64);
    for &(theta, phi) in &flat {
        let place = circles.point(theta, phi);
        let off = gap(other, place);
        if !(off > least && off <= reach) {
            continue;
        }
        let jet = circles.jet(theta, phi);
        let [tt, tp, pp] = jet.second;
        let shift = Shift::new(theta, jet.value, tt - tp * tp / pp);
        let shift = shift.ok_or(SweepDeclined::NearTouch)?;
        // They run level nowhere else in what the shift changes, but on the
        // one circle.
        let beside = |&(t, _): &(f64, f64)| {
            shift.reaches(t, 0.0)
                && (angle_near(t, theta) - theta).abs() > SAME_CIRCLE * shift.width
        };
        if flat.iter().any(beside) {
            return Err(SweepDeclined::NearTouch);
        }
        shifts.with(shift).ok_or(SweepDeclined::NearTouch)?;
        widest = widest.max(off);
        places.push(place);
    }
    circles.shifts = shifts;
    Ok((circles, places, widest))
}

fn singular_places(surface: &SurfaceGeometry, tolerance: &Tolerance) -> Vec<Point3> {
    let chart = ChartDescriptor::of(surface, tolerance);
    chart.singular_rows.iter().map(|row| row.point).collect()
}

/// Whether a ring as wide as it is thick, or thicker, has a point on its own
/// axis that lies on `other`: its chart gives no angle there.
fn through_itself(ring: &SurfaceGeometry, other: &SurfaceGeometry, tolerance: &Tolerance) -> bool {
    let SurfaceGeometry::Torus {
        center,
        axis,
        major_radius,
        minor_radius,
    } = ring
    else {
        return false;
    };
    let reach = tolerance.linear_reach();
    if major_radius - minor_radius > reach {
        return false;
    }
    let up = popkern_math::roots::half_chord(*minor_radius, *major_radius).unwrap_or(0.0);
    let axis = *axis * (1.0 / axis.length());
    [up, -up]
        .iter()
        .any(|h| gap(other, *center + axis * *h) <= reach)
}

#[cfg(test)]
#[path = "ring_tests.rs"]
mod tests;
