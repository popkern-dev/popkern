//! Which way round a chart a loop goes where its trims leave it open
//! (`geometry::chart::leaps` decides; this reads the trims off the body and
//! moves them).

use crate::geometry::chart::{ChartDescriptor, leaps};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, FaceHandle, HalfEdgeHandle, LoopHandle};

/// Samples along each trim.
const STATIONS: usize = 32;

/// A loop's fins, each with its trim sampled in the chart.
type LoopTrims = (Vec<HalfEdgeHandle>, Vec<Trim>);

/// Points of the chart along one trim.
type Trim = Vec<(f64, f64)>;

impl BRep {
    /// Each fin of the loop, its trim sampled at `stations` steps.
    fn loop_trims(&self, loop_: LoopHandle, stations: usize) -> Option<LoopTrims> {
        let fins = self.loop_half_edges(self.loops.get(loop_)?.half_edge)?;
        let trims = fins.iter().map(|&he| {
            let pc = self.half_edges.get(he)?.pcurve.as_ref()?;
            let read = |k: usize| {
                let p =
                    pc.point_at(pc.t_start + (pc.t_end - pc.t_start) * k as f64 / stations as f64);
                (p.x, p.y)
            };
            Some((0..=stations).map(read).collect())
        });
        let trims = trims.collect::<Option<_>>()?;
        Some((fins, trims))
    }

    /// Whether the loop's trims alone say which way round `face`'s chart it
    /// goes: every fin has one and none leaps to the next at a singular row.
    /// Whoever unwraps a loop's trims asks this first, and where they do not
    /// say reads the face's sense.
    pub fn loop_trims_run_on(
        &self,
        face: FaceHandle,
        loop_: LoopHandle,
        tolerance: &Tolerance,
    ) -> bool {
        let Some(surface) = self.faces.get(face).and_then(|f| f.surface.as_ref()) else {
            return false;
        };
        let Some((_, trims)) = self.loop_trims(loop_, 1) else {
            return false;
        };
        let chart = ChartDescriptor::of(&surface.geometry, tolerance);
        let next = trims.iter().cycle().skip(1);
        !trims
            .iter()
            .zip(next)
            .any(|(a, b)| leaps::leaps(&chart, &surface.geometry, a[1], b[0]))
    }

    /// Stand the two sides of each face that runs from one singular row of
    /// its chart to another so that its loop bounds the side its flag names:
    /// a flagged face lies left of its loop. Trims move whole periods only,
    /// so nothing moves in space. Returns the faces it changed; any other
    /// face is left as it is.
    pub fn turn_loops_to_their_side(&mut self, tolerance: &Tolerance) -> Vec<FaceHandle> {
        let faces: Vec<FaceHandle> = self.faces.keys().collect();
        faces
            .into_iter()
            .filter(|&face| self.turn_loop(face, tolerance, |_| true).is_some())
            .collect()
    }

    /// Stand the two sides of `face`'s seam a period apart where its trims,
    /// each written on its own, put both at one longitude and bound nothing.
    pub(in crate::topology) fn part_folded_seam(&mut self, face: FaceHandle) {
        self.turn_loop(face, &Tolerance::default(), leaps::bounds_nothing);
    }

    /// Turn `face`'s outer loop to the side its flag names, where its trims
    /// are such as `wanted` says. `None` where nothing is to be moved.
    fn turn_loop(
        &mut self,
        face: FaceHandle,
        tolerance: &Tolerance,
        wanted: fn(&[Trim]) -> bool,
    ) -> Option<()> {
        let data = self.faces.get(face)?;
        let surface = data.surface.as_ref()?;
        let chart = ChartDescriptor::of(&surface.geometry, tolerance);
        if chart.singular_rows.len() < 2 {
            return None;
        }
        let (fins, trims) = self.loop_trims(data.outer_loop, STATIONS)?;
        let trims = Some(trims).filter(|t| wanted(t))?;
        let (first, count, by) =
            leaps::shift_to_side(&chart, &surface.geometry, &trims, surface.orientation)?;
        for k in 0..count {
            let he = fins[(first + k) % fins.len()];
            let trim = self.half_edges[he].pcurve.as_ref();
            let trim = trim.map(|pc| pc.translated_uv(by, 0.0));
            self.set_fin_pcurve(he, trim);
        }
        Some(())
    }
}
