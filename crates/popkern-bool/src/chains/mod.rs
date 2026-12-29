//! Chains: an intersection curve cut once, where it crosses the boundaries
//! of the two faces it was made from, each stretch between cuts said to be
//! inside a face, outside it, or along one of its edges.
//!
//! **Cuts are places, not chart crossings.** A curve lies on both surfaces,
//! so it crosses a face's boundary where a boundary edge meets the other
//! face's surface ([`face_trim`]). Those places are roots, found for the
//! face pair once; a cut is where the curve passes one of them
//! ([`passes`]), and the piece ends on the root itself, so the pieces of
//! every curve through a place share it.
//!
//! **Stretches are read, never inferred.** Which side of a boundary a
//! stretch lies on is asked at points of it clear of the boundary
//! ([`reading`]). Points that disagree mean a crossing was missed: it is
//! searched for between them and the stretch is cut there, never outvoted.
//!
//! **Seams and turns.** A piece is cut as well where it crosses a seam
//! ([`seams`]), and where a face of many turns passes from one to the next
//! ([`turns`]).
//!
//! **Rules for joining.** Two cuts are one only within the linear reach of
//! each other, or where the curve stays within it of one edge from one cut
//! to the other (a touch, or a crossing too shallow to place closer). An
//! open curve ends on the one place it can't be told from ([`ends`]). Two
//! stretches are never joined across a cut that parts them. Reading that
//! keeps finding cuts stops with [`ChainDeclined::Unsettled`].

mod bulge;
mod ends;
mod face_trim;
mod leeway;
mod lenses;
mod pair;
mod passes;
mod piece_end;
mod reading;
mod seams;
mod touch_ends;
mod trimmed;
mod turns;

#[cfg(test)]
mod tests;

use popkern_core::geometry::Point3;
use std::cmp::Ordering;

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve_account::CurveEnd;
use popkern_core::geometry::curve_on_surface::CurveOnSurface;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::mechanism::{Mechanism, enabled};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, EdgeHandle, FaceHandle};

use face_trim::FaceTrim;
use leeway::Leeway;
pub(crate) use pair::PairCutter;
use passes::Run;
pub(crate) use seams::{Laid, with_seam_crossings};
use touch_ends::TouchEnd;
use turns::TurnLines;

/// Rounds of reading a curve that may bring no more cuts than it had before.
const IDLE_ROUNDS: usize = 16;

/// Why a curve has no chain.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum ChainDeclined {
    /// A face has no surface, or its boundary can't be read.
    #[error("the boundary of a face can't be read")]
    NoBoundary,
    /// A face doesn't say whether a point of the curve lies on it.
    #[error("a face does not say whether {at:?} lies on it")]
    Unread {
        /// The point.
        at: Point3,
    },
    /// Round after round moved the cuts and found no more of them.
    #[error("the cuts of the curve still move after {IDLE_ROUNDS} rounds, at {at:?}")]
    Unsettled {
        /// The last cut found.
        at: Point3,
    },
}

/// One of the two faces a curve was made from.
#[derive(Clone, Copy)]
struct Side<'a> {
    pub brep: &'a BRep,
    pub face: FaceHandle,
    pub surface: &'a SurfaceGeometry,
}

impl<'a> Side<'a> {
    /// `face` of `brep`; `None` without a surface.
    pub fn of(brep: &'a BRep, face: FaceHandle) -> Option<Self> {
        let surface = &brep.faces.get(face)?.surface.as_ref()?.geometry;
        Some(Self {
            brep,
            face,
            surface,
        })
    }
}

/// Where a stretch lies on one face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lying {
    /// Inside its boundary.
    Inside,
    /// Outside its boundary, or in a hole.
    Outside,
    /// Within the reach of this edge of it from end to end.
    Along(EdgeHandle),
}

/// What makes a place a cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum CutKind {
    /// The curve's own end.
    End,
    /// Found between two points read on different sides.
    Found,
    /// An edge meeting the other surface.
    Edge,
    /// A corner of a face.
    Corner,
}

/// A place the curve is cut at.
#[derive(Debug, Clone, Copy)]
struct Cut {
    t: f64,
    point: Point3,
    kind: CutKind,
    /// The face whose edge meets the other surface here, by its side.
    of: Option<usize>,
}

impl Cut {
    /// Whether the two are places of edges of different faces. Every pair
    /// either edge is in has its place, so neither gives way to a third.
    fn of_two_faces(&self, other: &Self) -> bool {
        matches!((self.of, other.of), (Some(a), Some(b)) if a != b)
    }
}

/// A stretch of the curve from one cut to the next.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    /// Its ends' places in the chain's cuts; a closed curve that no cut
    /// parts runs from none to none.
    ends: Option<[usize; 2]>,
    /// Its parameters, the second past the curve's range where it runs
    /// across the closure.
    range: (f64, f64),
    /// Where it lies on each face.
    lying: [Lying; 2],
}

/// A curve cut and read.
struct Chain {
    cuts: Vec<Cut>,
    stretches: Vec<Stretch>,
    /// The touches the curve ends at whose place is decided for all of the
    /// curves that end there.
    touches: Vec<TouchEnd>,
}

/// The boundaries of the two faces of a pair, each against the other's
/// surface: read once, for every curve of the pair.
struct PairTrims {
    trims: [FaceTrim; 2],
    /// The size of the smaller face.
    size: f64,
    /// Where each face's chart passes from one turn to the next.
    turns: TurnLines,
    /// The touches two or more curves of the pair end at.
    touch_ends: Vec<TouchEnd>,
}

impl PairTrims {
    fn of(sides: [Side<'_>; 2], tolerance: &Tolerance) -> Option<Self> {
        let [a, b] = sides;
        let trim = |x: Side<'_>, other: Side<'_>| {
            FaceTrim::of((x.brep, x.face), (other.brep, other.face), tolerance)
        };
        let size = |x: Side<'_>| {
            let extent = x.brep.face_extent_box(x.face)?;
            Some(extent.min.distance_to(&extent.max))
        };
        Some(Self {
            trims: [trim(a, b)?, trim(b, a)?],
            size: size(a)?.min(size(b)?),
            turns: TurnLines::of(sides),
            touch_ends: Vec::new(),
        })
    }

    /// Puts the places the boundaries touch the other surface at where the
    /// curves end on a touch of the surfaces, if they are one
    /// ([`FaceTrim::touch_at`]).
    fn touch_at_ends(&mut self, curves: &[&CurveOnSurface], sides: [Side<'_>; 2], reach: f64) {
        let touch = |c: &&CurveOnSurface| {
            let (t0, t1) = c.curve_3d.parameter_range();
            let ends = c.account.ends.into_iter().zip([t0, t1]);
            let on_touch = |(end, _): &(CurveEnd, f64)| match end {
                CurveEnd::SingularPoint | CurveEnd::TangentPoint => true,
                CurveEnd::Closed
                | CurveEnd::SurfaceEdge
                | CurveEnd::Continued
                | CurveEnd::Trimmed
                | CurveEnd::Stopped(_) => false,
            };
            let ends: Vec<Point3> = ends
                .filter(on_touch)
                .map(|(_, t)| c.curve_3d.point_at(t))
                .collect();
            ends
        };
        let ends: Vec<Point3> = curves.iter().flat_map(touch).collect();
        if ends.is_empty() {
            return;
        }
        let [a, b] = sides;
        for (trim, other) in self.trims.iter_mut().zip([b, a]) {
            trim.touch_at(&ends, other.surface, reach);
        }
    }
}

/// A stretch not yet read: the cuts it runs between, none on a curve with no
/// cut, and its span of the curve's parameter.
type Between = (Option<[usize; 2]>, (f64, f64));

impl Chain {
    /// Cuts `curve` at the boundaries of `sides` and reads its stretches.
    fn of(
        curve: &CurveOnSurface,
        sides: [Side<'_>; 2],
        trims: &PairTrims,
        tolerance: &Tolerance,
    ) -> Result<Self, ChainDeclined> {
        let run = Run::new(&curve.curve_3d);
        let leeway = Leeway::of(curve, sides, trims.size, tolerance);
        let mut chain = Self {
            cuts: Self::met(curve, &run, &leeway, trims),
            stretches: Vec::new(),
            touches: Vec::new(),
        };
        chain.settle_ends(curve, &leeway, trims);
        // A round that leaves more cuts than any before it found a crossing;
        // there are as many of those as the curve has. The others are counted.
        let (mut most, mut idle) = (0, 0);
        loop {
            chain.join_cuts(curve, tolerance);
            if chain.cuts.len() > most {
                (most, idle) = (chain.cuts.len(), 0);
            }
            let Some(cut) = chain.read(curve, sides, trims, &leeway)? else {
                return Ok(chain);
            };
            idle += 1;
            if idle == IDLE_ROUNDS {
                return Err(ChainDeclined::Unsettled { at: cut.point });
            }
        }
    }

    /// The cuts where the curve passes the places the boundaries meet the
    /// other surface, and an open curve's ends.
    fn met(
        curve: &CurveOnSurface,
        run: &Run<'_>,
        leeway: &Leeway<'_>,
        trims: &PairTrims,
    ) -> Vec<Cut> {
        let mut cuts = Vec::new();
        let sides = trims.trims.iter().enumerate();
        for (k, meeting) in sides.flat_map(|(k, t)| t.meetings.iter().map(move |m| (k, m))) {
            let kind = match meeting.corner {
                true => CutKind::Corner,
                false => CutKind::Edge,
            };
            let passes = bulge::passes(meeting, (curve, run), leeway);
            cuts.extend(passes.into_iter().map(|t| Cut {
                t,
                point: meeting.point,
                kind,
                of: Some(k),
            }));
        }
        if !curve.is_closed {
            let (t0, t1) = curve.curve_3d.parameter_range();
            cuts.extend([t0, t1].map(|t| Cut {
                t,
                point: curve.curve_3d.point_at(t),
                kind: CutKind::End,
                of: None,
            }));
        }
        cuts
    }

    /// Sorts the cuts along the curve and makes one of those within the
    /// linear reach of each other along it: the best placed stands for them.
    fn join_cuts(&mut self, curve: &CurveOnSurface, tolerance: &Tolerance) {
        let c = &curve.curve_3d;
        let (t0, t1) = c.parameter_range();
        let reach = tolerance.linear_reach();
        // A ring's two ends are one place in space and the whole ring apart.
        let overlap = enabled(Mechanism::JoinedCutsOverlap);
        let one_place = |a: f64, b: f64| {
            let (p, mid, q) = (c.point_at(a), c.point_at(0.5 * (a + b)), c.point_at(b));
            let touch = |t: &TouchEnd| [&p, &mid, &q].iter().all(|x| t.holds(x));
            p.distance_to(&q) <= reach && (!overlap || p.distance_to(&mid) <= reach)
                || self.touches.iter().any(touch)
        };
        self.cuts.sort_by(|a, b| a.t.total_cmp(&b.t));
        let mut kept: Vec<Cut> = Vec::with_capacity(self.cuts.len());
        // The first cut of the place being gathered: places never chain.
        let mut first = f64::NEG_INFINITY;
        for cut in self.cuts.drain(..) {
            match kept.last_mut() {
                Some(k) if one_place(first, cut.t) => {
                    if cut.kind > k.kind {
                        *k = cut;
                    }
                }
                _ => {
                    first = cut.t;
                    kept.push(cut);
                }
            }
        }
        // A closed curve's two ends are one place.
        if curve.is_closed && kept.len() > 1 {
            let (a, z) = (kept[0], kept[kept.len() - 1]);
            if one_place(t0, a.t) && one_place(z.t, t1) {
                kept.pop();
                if z.kind > a.kind {
                    kept[0] = z;
                }
            }
        }
        // An open curve ends where it ends, on the place found there.
        if !curve.is_closed && kept.len() > 1 {
            let n = kept.len();
            (kept[0].t, kept[n - 1].t) = (t0, t1);
        }
        self.cuts = kept;
    }

    /// The stretches between the cuts, not yet read.
    fn between(&self, curve: &CurveOnSurface) -> Vec<Between> {
        let (t0, t1) = curve.curve_3d.parameter_range();
        let n = self.cuts.len();
        if n == 0 {
            return vec![(None, (t0, t1))];
        }
        let open = (1..n).map(|k| (Some([k - 1, k]), (self.cuts[k - 1].t, self.cuts[k].t)));
        let across = curve.is_closed.then(|| {
            let (last, first) = (self.cuts[n - 1].t, self.cuts[0].t);
            (Some([n - 1, 0]), (last, first + (t1 - t0)))
        });
        open.chain(across).collect()
    }

    /// Reads every stretch, or changes the cuts where one can't be read as
    /// one: a crossing missed is added, and a stretch that never leaves the
    /// reach of an edge the other surface only touches or crosses there is
    /// one place. The changed cut is returned.
    fn read(
        &mut self,
        curve: &CurveOnSurface,
        sides: [Side<'_>; 2],
        trims: &PairTrims,
        leeway: &Leeway<'_>,
    ) -> Result<Option<Cut>, ChainDeclined> {
        self.stretches.clear();
        for (ends, range) in self.between(curve) {
            let on = |k: usize| reading::Reader {
                side: sides[k],
                trim: &trims.trims[k],
                touches: &self.touches,
                on: k,
                leeway,
            };
            let reads = [on(0).read(range)?, on(1).read(range)?];
            // Outside one face is outside the pair: where the other's
            // boundary parts such a stretch is nobody's question, and its
            // places there, clear of this face, were never solved for.
            let dropped = reads
                .iter()
                .any(|r| matches!(r, reading::Read::One(Lying::Outside)));
            let mut lying = [Lying::Outside; 2];
            for (k, read) in reads.into_iter().enumerate() {
                match read {
                    reading::Read::One(l) => lying[k] = l,
                    _ if dropped => {}
                    reading::Read::Touch { t, point, edge } => {
                        if let Some([from, to]) = ends
                            && from != to
                            && !self.cuts[from].of_two_faces(&self.cuts[to])
                        {
                            return Ok(Some(self.one_place([from, to], (t, point), curve)));
                        }
                        // The whole curve runs beside the edge, or the
                        // stretch from one face's place to the other's.
                        lying[k] = Lying::Along(edge);
                    }
                    reading::Read::Crosses { t, point } => {
                        let (t0, t1) = curve.curve_3d.parameter_range();
                        let cut = Cut {
                            t: if t >= t1 { t - (t1 - t0) } else { t },
                            point,
                            kind: CutKind::Found,
                            of: None,
                        };
                        self.cuts.push(cut);
                        return Ok(Some(cut));
                    }
                }
            }
            self.stretches.push(Stretch { ends, range, lying });
        }
        Ok(None)
    }

    /// Makes one cut of two that bound a touch: the better placed, a corner
    /// before an edge's place before one found between two readings before the
    /// curve's own end; two edges' places meet in the middle. An open curve still ends where it ends.
    fn one_place(
        &mut self,
        [from, to]: [usize; 2],
        (t, point): (f64, Point3),
        curve: &CurveOnSurface,
    ) -> Cut {
        let (t0, t1) = curve.curve_3d.parameter_range();
        let (a, b) = (self.cuts[from], self.cuts[to]);
        let mut one = match a.kind.cmp(&b.kind) {
            Ordering::Greater => a,
            Ordering::Less => b,
            Ordering::Equal if matches!(a.kind, CutKind::End | CutKind::Corner) => a,
            Ordering::Equal => Cut {
                t: if t >= t1 { t - (t1 - t0) } else { t },
                point,
                kind: a.kind,
                of: a.of,
            },
        };
        // Where the reading changed sides is where the curve passes the
        // place: with the place's own parameter the change is found again.
        for cut in [a, b] {
            if cut.kind == CutKind::Found {
                one.t = cut.t;
            }
        }
        if !curve.is_closed && from == 0 {
            one.t = a.t;
        } else if !curve.is_closed && to + 1 == self.cuts.len() {
            one.t = b.t;
        }
        self.cuts[from] = one;
        self.cuts.remove(to);
        one
    }
}
