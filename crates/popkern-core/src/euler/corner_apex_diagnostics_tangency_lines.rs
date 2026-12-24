//! Line intersections used as exact seeds for three-face tangency diagnostics.

use super::solve_3x3;
use crate::geometry::line_past_cone::LinePastCone;
use crate::geometry::line_past_round::LinePastRound;
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

#[derive(Clone, Copy)]
pub(super) struct PlaneEquation {
    pub(super) normal: Vec3,
    pub(super) offset: f64,
}

#[derive(Clone, Copy)]
pub(super) struct LineEquation {
    point: Point3,
    direction: Vec3,
}

#[derive(Clone, Copy)]
pub(super) struct CylinderEquation {
    pub(super) origin: Point3,
    pub(super) axis: Vec3,
    pub(super) radius: f64,
}

#[derive(Clone, Copy)]
pub(super) struct ConeEquation {
    pub(super) apex: Point3,
    pub(super) axis: Vec3,
    pub(super) half_angle: f64,
}

pub(super) fn plane_plane_offset_line(
    first: PlaneEquation,
    first_offset_delta: f64,
    second: PlaneEquation,
    second_offset_delta: f64,
    near: Point3,
) -> Option<LineEquation> {
    let direction = first.normal.cross(&second.normal).normalized()?;
    let near = Vec3::new(near.x, near.y, near.z);
    let point = solve_3x3(
        [first.normal, second.normal, direction],
        Vec3::new(
            first.offset + first_offset_delta,
            second.offset + second_offset_delta,
            direction.dot(&near),
        ),
    )?;
    Some(LineEquation {
        point: Point3::new(point.x, point.y, point.z),
        direction,
    })
}

pub(super) fn line_sphere_intersections(
    line: LineEquation,
    center: Point3,
    radius: f64,
) -> Vec<Point3> {
    on_line(
        line,
        LinePastRound::centre(line.point - center, line.direction),
        radius,
    )
}

pub(super) fn line_cylinder_intersections(
    line: LineEquation,
    cylinder: CylinderEquation,
    radius: f64,
) -> Vec<Point3> {
    let from_axis = line.point - cylinder.origin;
    let past = LinePastRound::axis(from_axis, line.direction, cylinder.axis);
    on_line(line, past, radius)
}

/// Where the line meets the round of `radius`: once where it touches
/// within the resolution.
fn on_line(line: LineEquation, past: Option<LinePastRound>, radius: f64) -> Vec<Point3> {
    let touch = crate::resolution::linear();
    past.map(|past| past.contacts(radius, touch, touch))
        .unwrap_or_default()
        .into_iter()
        .map(|t| line.point + line.direction * t)
        .collect()
}

/// Where the line is `offset_delta` off the cone. Those places are a cone
/// themselves, its apex moved back along the axis.
pub(super) fn line_cone_intersections(
    line: LineEquation,
    cone: ConeEquation,
    offset_delta: f64,
) -> Vec<Point3> {
    let touch = crate::resolution::linear();
    let apex = cone.apex - cone.axis * (offset_delta / cone.half_angle.psin());
    let from_apex = line.point - apex;
    let along = |t: &f64| (from_apex + line.direction * *t).dot(&cone.axis);
    LinePastCone::new(from_apex, line.direction, cone.axis, cone.half_angle)
        .map(|past| past.contacts((f64::NEG_INFINITY, f64::INFINITY), touch, touch))
        .unwrap_or_default()
        .into_iter()
        // The nappe the cone's surface is on.
        .filter(|t| along(t) >= -touch)
        .map(|t| line.point + line.direction * t)
        .collect()
}

#[cfg(test)]
#[path = "corner_apex_diagnostics_tangency_lines_tests.rs"]
mod tests;
