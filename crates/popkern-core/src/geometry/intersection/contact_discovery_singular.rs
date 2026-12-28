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
use super::{Gap, ParamWindow, evaluated_normal, grid, into_window};
use crate::geometry::Point3;
use crate::geometry::chart::{
    Axis, ChartDescriptor, ChartedSurface, RegularChart, SingularKind, regular_chart,
};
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
    let discs = discs(s1, w1, scale);
    let found = discs.iter().filter_map(|disc| {
        let (g, _) = gap
            .s2
            .closest_point(&disc.centre)
            .and_then(|foot| gap.reading(&disc.centre, foot))?;
        (g.abs() <= 0.5 * disc.radius + 10.0 * scale.linear)
            .then(|| disc.critical(s1, gap, w1, (0.0, 0.0)))?
    });
    found.collect()
}

/// The critical point of `gap` a walk from `seed` reaches in the
/// projection of the pole `seed` stands beside; `None` away from the poles.
/// A trace running into a ball's pole, where it crosses another, looked for
/// the crossing in the face chart, was not drawn to it and turned back
/// 1.6e-4 past it (SR-V 13049).
pub(super) fn critical_beside_singular_row(
    s1: &SurfaceGeometry,
    gap: &Gap<'_>,
    w1: ParamWindow,
    seed: (f64, f64),
    scale: ContactScale,
) -> Option<((f64, f64), f64)> {
    let p = s1.point_at(seed.0, seed.1);
    discs(s1, w1, scale)
        .iter()
        .filter(|disc| disc.centre.distance_to(&p) < disc.radius)
        .find_map(|disc| disc.critical(s1, gap, w1, disc.chart.local_at(seed, &p)))
}

/// The share of the resolution under which a rise of the gap is none.
const NO_RISE: f64 = 1e-3;

/// The pole of `s1` that is the contact at `uv` on it, as far as can be
/// told: its parameters and the foot on `s2`. The gap climbs less than a
/// thousandth of the resolution from the contact to it (its slope at the
/// pole over the way there; the gap alone is level along a crossing's arms
/// too). A pole is a vertex of its face, and a node beside it left edges a
/// micron long.
pub(super) fn indistinct_row(
    s1: &SurfaceGeometry,
    gap: &Gap<'_>,
    w1: ParamWindow,
    uv: (f64, f64),
    scale: ContactScale,
) -> Option<((f64, f64), (f64, f64))> {
    let p = s1.point_at(uv.0, uv.1);
    discs(s1, w1, scale).iter().find_map(|disc| {
        let way = p.distance_to(&disc.centre);
        if way >= disc.radius {
            return None;
        }
        let (g, foot) = gap.reading(&disc.centre, gap.s2.closest_point(&disc.centre)?)?;
        let on_row = into_window(s1, disc.chart.row_reached_from(s1, uv), w1)?;
        let slope = evaluated_normal(s1, on_row)?
            .cross(&evaluated_normal(gap.s2, foot)?)
            .length();
        (g.abs() <= scale.linear && slope * way <= NO_RISE * scale.linear).then_some((on_row, foot))
    })
}

/// A pole's projection and how far round it it is searched.
struct Disc {
    centre: Point3,
    radius: f64,
    chart: RegularChart,
}

/// The discs round the poles of `s1`'s chart in `w1`.
fn discs(s1: &SurfaceGeometry, w1: ParamWindow, scale: ContactScale) -> Vec<Disc> {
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
        let chart = regular_chart(&descriptor, s1, at, scale.linear);
        if chart.origin().is_some() {
            out.push(Disc {
                centre: row.point,
                radius: row.point.distance_to(&s1.point_at(beside.0, beside.1)),
                chart,
            });
        }
    }
    out
}

impl Disc {
    /// The critical point of `gap` a walk from `start` (the projection's
    /// coordinates) reaches inside the disc.
    fn critical(
        &self,
        s1: &SurfaceGeometry,
        gap: &Gap<'_>,
        w1: ParamWindow,
        start: (f64, f64),
    ) -> Option<((f64, f64), f64)> {
        let r = self.radius;
        let disc = ((-r, r), (-r, r));
        let charted = ChartedSurface::new(s1, self.chart.clone(), disc);
        let (xy, g0) = newton_critical((&charted, (None, None)), gap, start, STEP * r, disc)?;
        // A walk stopped at the disc's edge found nothing in it.
        if xy.0.phypot(xy.1) >= r {
            return None;
        }
        let uv = into_window(s1, charted.face_uv(xy.0, xy.1)?, w1)?;
        Some((uv, g0))
    }
}
