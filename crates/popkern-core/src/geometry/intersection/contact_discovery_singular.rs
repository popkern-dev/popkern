//! Critical points of the gap at and beside a chart's poles.
//!
//! Beside its pole the face chart is polar about a point that is not the
//! contact: a touch a distance `d` from the pole draws Newton only from
//! about `d` round it, and no grid starts there. Balls touching within
//! 1e-7 of a pole were read as apart and their difference served with the
//! touch in it (PK-1428). In the pole projection (`chart/regular.rs`) the
//! surface is a graph over its tangent plane and the gap as smooth as
//! anywhere, so the walk starts at the pole itself.

use super::newton::newton_critical;
use super::{Gap, ParamWindow, grid, into_window};
use crate::geometry::chart::{Axis, ChartDescriptor, ChartedSurface, SingularKind, regular_chart};
use crate::geometry::intersection::contact_classify::ContactScale;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// Grid steps from a pole its projection is searched over: past the first
/// station, whose own walk covers the rest.
const REACH: f64 = 2.0;
/// The walk's difference step, as a share of the disc's radius.
const STEP: f64 = 1e-3;

/// The critical points of `gap` over the disc round each pole of `s1`'s
/// chart lying in `w1`: parameters on `s1` and the gap there.
pub(super) fn critical_about_singular_rows(
    s1: &SurfaceGeometry,
    gap: &Gap<'_>,
    w1: ParamWindow,
    scale: ContactScale,
) -> Vec<((f64, f64), f64)> {
    let tolerance = Tolerance::default();
    if !ChartDescriptor::has_singular_row(s1, tolerance.linear()) {
        return Vec::new();
    }
    let descriptor = ChartDescriptor::of(s1, &tolerance);
    let (du, dv) = grid::steps(w1);
    let middle = (0.5 * (w1.0.0 + w1.0.1), 0.5 * (w1.1.0 + w1.1.1));
    let mut out = Vec::new();
    for row in &descriptor.singular_rows {
        if row.kind != SingularKind::Chart {
            continue;
        }
        // Into the window from the row, along the direction across it.
        let inward = |mid: f64| if mid >= row.at { 1.0 } else { -1.0 };
        let (at, beside) = match row.axis {
            Axis::V => (
                (middle.0, row.at),
                (middle.0, row.at + REACH * dv * inward(middle.1)),
            ),
            Axis::U => (
                (row.at, middle.1),
                (row.at + REACH * du * inward(middle.0), middle.1),
            ),
        };
        if into_window(s1, at, w1).is_none() {
            continue;
        }
        let radius = row.point.distance_to(&s1.point_at(beside.0, beside.1));
        let Some((g, _)) = gap
            .s2
            .closest_point(&row.point)
            .and_then(|foot| gap.reading(&row.point, foot))
        else {
            continue;
        };
        if g.abs() > 0.5 * radius + 10.0 * scale.linear {
            continue;
        }
        let chart = regular_chart(&descriptor, s1, at, scale.linear);
        if chart.origin().is_none() {
            continue;
        }
        let disc = ((-radius, radius), (-radius, radius));
        let charted = ChartedSurface::new(s1, chart, disc);
        let Some((xy, g0)) = newton_critical(&charted, gap, (0.0, 0.0), STEP * radius, disc) else {
            continue;
        };
        // A walk stopped at the disc's edge found nothing in it.
        if xy.0.phypot(xy.1) >= radius {
            continue;
        }
        let on_face = charted
            .face_uv(xy.0, xy.1)
            .and_then(|uv| into_window(s1, uv, w1));
        out.extend(on_face.map(|uv| (uv, g0)));
    }
    out
}
