//! Reading a face's rings in its chart, and choosing where its seam runs.

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::chart::ops::{forward_offset, nearest_offset, shift_toward};
use crate::geometry::chart::{Axis, ChartDescriptor};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry, SurfaceOnFace};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, HalfEdgeHandle, LoopHandle};
use std::rc::Rc;

/// Samples along each trim.
const STATIONS: usize = 32;
/// Places tried beside the rings' own vertices.
const PLACES: usize = 24;
/// How far from a hole the seam keeps, as a part of the period.
const CLEARANCE: f64 = 1.0e-3;

/// A chart read with its rings along the first coordinate.
pub(super) struct Chart {
    pub(super) surface: SurfaceGeometry,
    pub(super) descriptor: Rc<ChartDescriptor>,
    pub(super) flag: bool,
    /// The rings run round v (a torus's tube).
    pub(super) round_v: bool,
    /// The period round the rings.
    pub(super) period: f64,
}

impl Chart {
    /// `None` where the chart does not close round the rings.
    pub(super) fn of(face: &SurfaceOnFace, round_v: bool, tolerance: &Tolerance) -> Option<Self> {
        let descriptor = ChartDescriptor::of(&face.geometry, tolerance);
        let round = if round_v { Axis::V } else { Axis::U };
        Some(Self {
            period: descriptor.period(round)?.period,
            surface: face.geometry.clone(),
            descriptor,
            flag: face.orientation,
            round_v,
        })
    }

    pub(super) fn uv(&self, along: f64, across: f64) -> (f64, f64) {
        if self.round_v {
            (across, along)
        } else {
            (along, across)
        }
    }

    pub(super) fn point(&self, along: f64, across: f64) -> Point3 {
        let (u, v) = self.uv(along, across);
        self.surface.point_at(u, v)
    }

    /// `d` taken to the nearest whole period, round the rings.
    fn wrapped(&self, d: f64) -> f64 {
        nearest_offset(d, 0.0, self.period)
    }

    /// The period across the rings, on a chart closed both ways.
    fn period_across(&self) -> Option<f64> {
        let across = if self.round_v { Axis::U } else { Axis::V };
        self.descriptor.period(across).map(|c| c.period)
    }

    /// Which way across the chart the face lies from a ring that turns
    /// `turn`: a flagged face lies left of its loop.
    pub(super) fn side_of(&self, turn: i64) -> f64 {
        let left = if (turn > 0) == self.flag { 1.0 } else { -1.0 };
        if self.round_v { -left } else { left }
    }

    /// From one ring's coordinate across to the other's: on a chart closed
    /// that way too, round the side the face lies, else the one way there is.
    pub(super) fn across(&self, from: f64, to: f64, side: f64) -> f64 {
        match self.period_across() {
            Some(period) if side > 0.0 => forward_offset(to, from, period),
            Some(period) => -forward_offset(from, to, period),
            None => to - from,
        }
    }

    /// The singular row on `side`: a cone has the one, whatever its flag
    /// says.
    pub(super) fn row_on(&self, side: f64) -> Option<f64> {
        let rows = self.descriptor.singular_rows.iter();
        let rows = rows.filter(|r| r.axis == Axis::V && !self.round_v);
        rows.map(|r| r.at)
            .max_by(|a, b| (side * a).total_cmp(&(side * b)))
    }
}

/// A loop of the face, sampled in its chart.
pub(super) struct Ring {
    pub(super) fins: Vec<HalfEdgeHandle>,
    /// +1 or −1 round the chart, 0 for a hole.
    pub(super) turn: i64,
    /// Each fin's trim at its stations, `(along, across)`.
    trims: Vec<Vec<(f64, f64)>>,
}

impl Ring {
    pub(super) fn read(brep: &BRep, chart: &Chart, loop_: LoopHandle, turn: i64) -> Option<Self> {
        let fins = brep.loop_half_edges(brep.loops.get(loop_)?.half_edge)?;
        let trims = fins.iter().map(|&he| {
            (0..=STATIONS)
                .map(|k| brep.trim_at(chart, he, k as f64 / STATIONS as f64))
                .collect::<Option<Vec<_>>>()
        });
        let trims = trims.collect::<Option<Vec<_>>>()?;
        Some(Self { fins, turn, trims })
    }

    /// Whether the line `along` cuts the ring at one place and nowhere
    /// else touches it: cut there, the ring runs one period. A ring that
    /// turns back at a corner on the line would reach past the seam, and
    /// its face be wider than the chart.
    fn cut_once(&self, chart: &Chart, along: f64, tolerance: &Tolerance) -> bool {
        let line = |&(x, across): &(f64, f64)| {
            let d = chart.wrapped(x - along);
            let on = 4.0 * d.abs() < chart.period && {
                let (here, there) = (chart.point(x, across), chart.point(along, across));
                tolerance.within_linear(here.distance_to(&there))
            };
            if on { 0.0 } else { d }
        };
        let all: Vec<f64> = self.trims.iter().flatten().map(line).collect();
        let next = |k: usize| all[(k + 1) % all.len()];
        let mut over = (0..all.len()).filter(|&k| crosses(chart, all[k], next(k)));
        let (Some(k), None) = (over.next(), over.next()) else {
            return false;
        };
        // The samples on the line stand together, at the crossing.
        let n = all.len();
        let back = (0..n).take_while(|i| all[(k + n - i) % n] == 0.0).count();
        let on = (1..=n).take_while(|i| all[(k + i) % n] == 0.0).count();
        all.iter().filter(|d| **d == 0.0).count() == back + on
    }

    /// Whether the hole keeps clear of the line `along`.
    fn clear_of(&self, chart: &Chart, along: f64) -> bool {
        let off = |p: &(f64, f64)| chart.wrapped(p.0 - along);
        let all: Vec<f64> = self.trims.iter().flatten().map(off).collect();
        let mut next = all.iter().zip(all.iter().cycle().skip(1));
        all.iter().all(|d| d.abs() >= CLEARANCE * chart.period)
            && !next.any(|(a, b)| crosses(chart, *a, *b))
    }
}

/// Whether a trim goes over the seam's line between offsets `a` and `b`. A
/// sample on the line counts to its upper side, so that one standing there
/// is crossed once, neither missed nor counted twice.
fn crosses(chart: &Chart, a: f64, b: f64) -> bool {
    (a >= 0.0) != (b >= 0.0) && 2.0 * (a - b).abs() < chart.period
}

/// Where the seam runs: the first place that cuts each ring once and no hole
/// comes near, places where most rings have a vertex first.
pub(super) fn seam_place(
    brep: &BRep,
    chart: &Chart,
    rings: &[Ring],
    holes: &[Ring],
    tolerance: &Tolerance,
) -> Option<f64> {
    let own = rings.iter().flat_map(|r| &r.trims);
    let mut places: Vec<f64> = own.filter_map(|t| t.first().map(|p| p.0)).collect();
    let first = *places.first()?;
    places.extend((1..PLACES).map(|k| first + chart.period * k as f64 / PLACES as f64));
    places.retain(|&at| {
        rings.iter().all(|r| r.cut_once(chart, at, tolerance))
            && holes.iter().all(|h| h.clear_of(chart, at))
    });
    let splits = |at: f64| {
        let whole = |r: &&Ring| brep.start_on(chart, r, at, tolerance).is_none();
        rings.iter().filter(whole).count()
    };
    let mut best: Option<(usize, f64)> = None;
    for at in places {
        let n = splits(at);
        if best.is_none_or(|(fewest, _)| n < fewest) {
            best = Some((n, at));
        }
    }
    best.map(|(_, at)| at)
}

impl BRep {
    /// The fin's trim a fraction `f` of the way along it.
    fn trim_at(&self, chart: &Chart, he: HalfEdgeHandle, f: f64) -> Option<(f64, f64)> {
        let pc = self.half_edges.get(he)?.pcurve.as_ref()?;
        let p = pc.point_at(pc.t_start + (pc.t_end - pc.t_start) * f);
        Some(chart.uv(p.x, p.y))
    }

    /// Where the fin's trim starts, `(along, across)`.
    pub(super) fn fin_start(&self, chart: &Chart, he: HalfEdgeHandle) -> Option<(f64, f64)> {
        self.trim_at(chart, he, 0.0)
    }

    /// The ring's fin whose first vertex stands on the line `along`.
    fn start_on(
        &self,
        chart: &Chart,
        ring: &Ring,
        along: f64,
        tolerance: &Tolerance,
    ) -> Option<HalfEdgeHandle> {
        ring.fins.iter().copied().find(|&he| {
            let at = self.fin_start(chart, he);
            let held = self.half_edges.get(he);
            let held = held.and_then(|h| self.vertices.get(h.origin));
            // Beside a singular row every line of the chart is near: the angle too.
            at.zip(held).is_some_and(|((x, across), v)| {
                4.0 * chart.wrapped(x - along).abs() < chart.period
                    && tolerance.within_linear(v.position.distance_to(&chart.point(along, across)))
            })
        })
    }

    /// The ring's fin that starts on the line `along`, its edge split
    /// there where no vertex stands on it.
    pub(super) fn ring_start_at(
        &mut self,
        chart: &Chart,
        ring: &Ring,
        along: f64,
        tolerance: &Tolerance,
    ) -> Result<Option<HalfEdgeHandle>, CoreError> {
        if let Some(he) = self.start_on(chart, ring, along, tolerance) {
            return Ok(Some(he));
        }
        for (&he, trim) in ring.fins.iter().zip(&ring.trims) {
            let off = |p: (f64, f64)| chart.wrapped(p.0 - along);
            let Some(k) = (0..STATIONS).find(|&k| crosses(chart, off(trim[k]), off(trim[k + 1])))
            else {
                continue;
            };
            let low = off(trim[k]) >= 0.0;
            let (mut lo, mut hi) = (k as f64, (k + 1) as f64);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                match self.trim_at(chart, he, mid / STATIONS as f64) {
                    Some(p) if (off(p) >= 0.0) == low => lo = mid,
                    Some(_) => hi = mid,
                    None => return Ok(None),
                }
            }
            let Some((_, across)) = self.trim_at(chart, he, hi / STATIONS as f64) else {
                return Ok(None);
            };
            let at = chart.point(along, across);
            let loop_ = self.half_edges[he].loop_;
            let split = self.split_edge_at_point(self.half_edges[he].edge, at, tolerance)?;
            let fins = self.loop_half_edges(self.loops[loop_].half_edge);
            let mut fins = fins.into_iter().flatten();
            return Ok(fins.find(|&h| self.half_edges[h].origin == split.vertex));
        }
        Ok(None)
    }

    /// Move the trims from `first` up to `stop` whole periods, so that they
    /// chain from `at`. Returns where they end.
    pub(super) fn chain_fins(
        &mut self,
        chart: &Chart,
        first: HalfEdgeHandle,
        stop: HalfEdgeHandle,
        mut at: (f64, f64),
    ) -> Option<(f64, f64)> {
        let mut he = first;
        while he != stop {
            let start = self.fin_start(chart, he)?;
            self.shift_fin(chart, he, (at.0 - start.0, at.1 - start.1));
            at = self.trim_at(chart, he, 1.0)?;
            he = self.half_edges.get(he)?.next;
        }
        Some(at)
    }

    /// Move a hole's trims whole periods into the band the loop encloses.
    pub(super) fn hole_into_band(
        &mut self,
        chart: &Chart,
        hole: &Ring,
        ((x0, x1), (y0, y1)): ((f64, f64), (f64, f64)),
    ) {
        let Some(&(x, y)) = hole.trims.first().and_then(|t| t.first()) else {
            return;
        };
        let by = (0.5 * (x0 + x1) - x, 0.5 * (y0 + y1) - y);
        for &he in &hole.fins {
            self.shift_fin(chart, he, by);
        }
    }

    /// Move the fin's trim by the whole periods nearest `by`.
    fn shift_fin(&mut self, chart: &Chart, he: HalfEdgeHandle, by: (f64, f64)) {
        let (du, dv) = shift_toward(&chart.descriptor, (0.0, 0.0), chart.uv(by.0, by.1));
        if du == 0.0 && dv == 0.0 {
            return;
        }
        let moved = self.half_edges[he].pcurve.as_ref();
        let moved = moved.map(|pc| pc.translated_uv(du, dv));
        self.set_fin_pcurve(he, moved);
    }
}
