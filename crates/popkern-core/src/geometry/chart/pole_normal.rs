//! A surface's normal at and beside a chart's pole.
//!
//! Beside a pole one partial vanishes, and what is left of it is rounding
//! over the distance: a ball three metres from the origin reads its normal
//! 1e-8 off at 1e-8 from its pole, which moves a contact found there by as
//! much (PK-1428). At the pole itself the directions of two meridians span
//! the tangent plane exactly.

use super::descriptor::{Axis, ChartDescriptor, SingularKind, SingularRow};
use crate::geometry::Vec3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::tolerance::Tolerance;

/// The share of the range across a pole within which the normal is read
/// from the pole's own and one this far out, on the same meridian. Its
/// error is this share times the distance in curvatures, and the station's
/// own rounding falls with the distance.
const STATION: f64 = 1e-4;
/// Partials whose directions span less than this are a pole's.
const COLLAPSED: f64 = 1e-3;
/// The cosine past which the plane's normal and the one read beside it are
/// one smooth surface's.
const SMOOTH: f64 = 0.995;
/// Meridians tried for the pair that spans the tangent plane best.
const MERIDIANS: usize = 8;

/// The unit normal at `uv` in the sense of `∂u × ∂v`: the partials' own
/// where the chart is regular, read off the pole where `uv` lies at or
/// beside one. `None` where neither exists (a cone's apex).
///
/// Its sense is `∂u × ∂v`'s, every evaluator's (`normal_at`), the one a
/// face's orientation turns. At a pole that product is rounding: its sign
/// says nothing, and taken for the sense it read a ball resting inside
/// another on its own pole as the outer one (corpus BB-I 16157).
pub fn unit_normal(s: &SurfaceGeometry, uv: (f64, f64)) -> Option<Vec3> {
    let (su, sv) = s.first_partials(uv.0, uv.1);
    let (a, b) = (su.length(), sv.length());
    let own = || su.normalized()?.cross(&sv.normalized()?).normalized();
    if a.min(b) > COLLAPSED * a.max(b) {
        return own();
    }
    beside_a_pole(s, uv).or_else(own)
}

fn beside_a_pole(s: &SurfaceGeometry, uv: (f64, f64)) -> Option<Vec3> {
    let tolerance = Tolerance::default();
    if !ChartDescriptor::has_singular_row(s, tolerance.linear()) {
        return None;
    }
    let d = ChartDescriptor::of(s, &tolerance);
    d.singular_rows.iter().find_map(|row| {
        let across = match row.axis {
            Axis::U => (uv.0 - row.at, d.domain.0),
            Axis::V => (uv.1 - row.at, d.domain.1),
        };
        let (off, (lo, hi)) = across;
        let out = STATION * if (hi - lo).is_finite() { hi - lo } else { 1.0 };
        if row.kind != SingularKind::Chart || off.abs() >= out {
            return None;
        }
        let pole = at_pole(s, row, &d)?;
        if off == 0.0 {
            return Some(pole);
        }
        let station = match row.axis {
            Axis::U => (row.at + out.copysign(off), uv.1),
            Axis::V => (uv.0, row.at + out.copysign(off)),
        };
        let (su, sv) = s.first_partials(station.0, station.1);
        let far = su.normalized()?.cross(&sv.normalized()?).normalized()?;
        (pole + (far - pole) * (off.abs() / out)).normalized()
    })
}

/// The normal at a singular row's point, in the sense of `∂u × ∂v` beside
/// it: the cross of two meridians' directions there. `None` where no two
/// span a plane (a row of one direction) or the point is a geometric
/// singularity.
pub(super) fn at_pole(s: &SurfaceGeometry, row: &SingularRow, d: &ChartDescriptor) -> Option<Vec3> {
    let (across, (lo, hi)) = match row.axis {
        Axis::U => (d.domain.0, d.domain.1),
        Axis::V => (d.domain.1, d.domain.0),
    };
    if row.kind != SingularKind::Chart || !(hi - lo).is_finite() {
        return None;
    }
    let along = |k: usize| lo + (hi - lo) * (k as f64 + 0.5) / MERIDIANS as f64;
    let meridian = |k: usize| {
        let (su, sv) = match row.axis {
            Axis::U => s.first_partials(row.at, along(k)),
            Axis::V => s.first_partials(along(k), row.at),
        };
        match row.axis {
            Axis::U => su.normalized(),
            Axis::V => sv.normalized(),
        }
    };
    let first = meridian(0)?;
    let spanning = (1..MERIDIANS)
        .filter_map(meridian)
        .map(|m| first.cross(&m))
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .filter(|n| n.length() > COLLAPSED)?
        .normalized()?;
    // Its sense from the chart a station off the row.
    let span = if (across.1 - across.0).is_finite() {
        across.1 - across.0
    } else {
        1.0
    };
    let inward = if (row.at - across.0).abs() <= (row.at - across.1).abs() {
        STATION * span
    } else {
        -STATION * span
    };
    let (su, sv) = match row.axis {
        Axis::U => s.first_partials(row.at + inward, along(0)),
        Axis::V => s.first_partials(along(0), row.at + inward),
    };
    let beside = su.normalized()?.cross(&sv.normalized()?);
    // A chart singularity's normal is the limit from every side; one that
    // is not (a cusp) has none.
    let agrees = beside.normalized()?.dot(&spanning);
    (agrees.abs() > SMOOTH).then(|| spanning * agrees.signum())
}
