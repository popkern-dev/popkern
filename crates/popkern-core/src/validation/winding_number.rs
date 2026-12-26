//! The winding number of a point about a closed set of faces: whether a
//! region holds it, where no ray decides (PK-1424).
//!
//! Gauss: the flux of (p − q) / |p − q|³ over the faces, over 4π, is 1
//! inside the region they bound and 0 outside. It is summed over cells of
//! each face's chart, a cell split until it is small beside its distance
//! from the point, so a point close to a face is read as well as one far
//! from it and a far face costs one cell. The sum is a whole number only
//! up to the cells' error: two sums, the second of finer cells, must lie
//! by one whole number, or the answer is undecided.

use std::rc::Rc;

use crate::answer::{Answer, UndecidedReason};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::topology::{BRep, FaceHandle, RegionHandle, RegionKind, ShellHandle};

use super::face_outline::FaceOutline;
use super::material_sense::ChartWindow;

/// A cell's extent over its distance from the point, sum by sum.
const CELL_RATIOS: [f64; 4] = [0.5, 0.25, 0.125, 0.0625];
/// How far from a whole number a settled sum may lie.
const SETTLED: f64 = 0.1;
/// Cells one sum may visit before it is given up.
const MAX_CELLS: usize = 200_000;

impl BRep {
    /// The winding number of `q` about the closed signed face set
    /// `sides`: 1 inside the region the sides bound, 0 outside (−1 for
    /// sides signed the other way). Undecided
    /// ([`UndecidedReason::WindingUnsettled`]) where the sum does not
    /// settle on a whole number: `q` on a face, or faces that do not
    /// close.
    pub fn winding_about(&self, sides: &[(FaceHandle, f64)], q: Point3) -> Answer<i32> {
        let faces = self.wound_faces(sides, &q);
        let mut last: Option<f64> = None;
        for ratio in CELL_RATIOS {
            let Some(sum) = winding_sum(&faces, q, ratio) else {
                break;
            };
            let whole = sum.round();
            let settled = |w: f64| (w - whole).abs() <= SETTLED;
            if settled(sum) && last.is_some_and(settled) {
                return Answer::Known(whole as i32);
            }
            last = Some(sum);
        }
        Answer::Undecided(UndecidedReason::WindingUnsettled { winding: last })
    }

    /// The winding number of `q` about `region`'s boundary, every shell
    /// of it read with its sides signed (+1 where the region lies behind
    /// a face, −1 in front): 1 inside the region, 0 outside it or in a
    /// cavity of it.
    pub fn region_winding(&self, region: RegionHandle, q: Point3) -> Answer<i32> {
        self.winding_about(&self.sides_of(&|r| r == region), q)
    }

    /// Whether `q` lies in the body's material: in one of its solid
    /// regions. A body whose shells are not sorted into regions yet, or
    /// whose faces all point into it, is read by its faces alone.
    pub fn material_holds(&self, q: Point3) -> Answer<bool> {
        self.material_holds_among(q, &|_| true)
    }

    /// [`Self::material_holds`] of the faces `among` accepts alone: a
    /// shell of the body, read whichever way its faces point.
    pub fn material_holds_among(
        &self,
        q: Point3,
        among: &dyn Fn(FaceHandle) -> bool,
    ) -> Answer<bool> {
        let mut sides = self.sides_of(&|r| self.region_kind(r) == Some(RegionKind::Solid));
        if sides.is_empty() {
            sides = self.faces.keys().map(|f| (f, 1.0)).collect();
        }
        sides.retain(|(f, _)| among(*f));
        self.winding_about(&sides, q).map(|w| w != 0)
    }

    /// The faces with exactly one side in the regions `inside` accepts,
    /// signed by which.
    fn sides_of(&self, inside: &dyn Fn(RegionHandle) -> bool) -> Vec<(FaceHandle, f64)> {
        let holds = |shell| self.shell_region(shell).is_some_and(inside);
        self.faces
            .iter()
            .filter_map(|(h, f)| match (holds(f.back), holds(f.front)) {
                (true, false) => Some((h, 1.0)),
                (false, true) => Some((h, -1.0)),
                _ => None,
            })
            .collect()
    }

    /// The faces with one side in `shell`: +1 where its region lies behind
    /// the face, -1 in front.
    pub(crate) fn shell_sides(&self, shell: ShellHandle) -> Vec<(FaceHandle, f64)> {
        self.faces
            .iter()
            .filter_map(|(h, f)| match (f.back == shell, f.front == shell) {
                (true, false) => Some((h, 1.0)),
                (false, true) => Some((h, -1.0)),
                _ => None,
            })
            .collect()
    }

    /// The faces of `sides` ready to be summed about `q`.
    fn wound_faces(&self, sides: &[(FaceHandle, f64)], q: &Point3) -> Vec<WoundFace<'_>> {
        sides
            .iter()
            .filter_map(|&(face, sign)| {
                let sof = self.faces.get(face)?.surface.as_ref()?;
                let window = self.face_chart_window(face)?;
                Some(WoundFace {
                    surface: &sof.geometry,
                    sign: if sof.orientation { sign } else { -sign },
                    window,
                    outline: FaceOutline::about(self, face, &sof.geometry, window, q)?,
                })
            })
            .collect()
    }
}

/// A face to sum: its surface, the sign of its normal in the sum, its
/// chart window and its outline there.
struct WoundFace<'a> {
    surface: &'a SurfaceGeometry,
    sign: f64,
    window: ChartWindow,
    outline: FaceOutline,
}

/// One sum over `faces`, its cells no wider than `ratio` of their
/// distance from `q`. `None` past [`MAX_CELLS`].
fn winding_sum(faces: &[WoundFace<'_>], q: Point3, ratio: f64) -> Option<f64> {
    let mut flux = 0.0;
    let mut visited = 0usize;
    for face in faces {
        let mut cells = face.first_cells();
        while let Some(cell) = cells.pop() {
            visited += 1;
            if visited > MAX_CELLS {
                return None;
            }
            // Clear of the outline a cell is inside or outside whole.
            let cell = match cell.trim {
                CellTrim::Crossed(_) => face.trimmed(cell),
                _ => cell,
            };
            if matches!(cell.trim, CellTrim::Outside) {
                continue;
            }
            let su = face.surface.partial_u(cell.u, cell.v) * cell.du;
            let sv = face.surface.partial_v(cell.u, cell.v) * cell.dv;
            let r: Vec3 = face.surface.point_at(cell.u, cell.v) - q;
            let d = r.length();
            if su.length() + sv.length() > ratio * d && cell.divisible() {
                cell.split(su.length(), sv.length(), &mut cells);
                continue;
            }
            let inside = match cell.trim {
                CellTrim::Inside => true,
                _ => face.outline.holds(cell.u, cell.v),
            };
            if d > 0.0 && inside {
                flux += face.sign * r.dot(&su.cross(&sv)) / (d * d * d);
            }
        }
    }
    Some(flux / (4.0 * std::f64::consts::PI))
}

impl WoundFace<'_> {
    /// The cells its window is first cut into: one on a plane, flat over
    /// any cell; a curved chart's middle says little about a whole turn.
    fn first_cells(&self) -> Vec<Cell> {
        let ((u0, u1), (v0, v1)) = self.window;
        let base = if matches!(self.surface, SurfaceGeometry::Plane { .. }) {
            1
        } else {
            6
        };
        let (du, dv) = ((u1 - u0) / base as f64, (v1 - v0) / base as f64);
        if du.abs() < f64::EPSILON || dv.abs() < f64::EPSILON {
            return Vec::new();
        }
        let all: Rc<[u32]> = (0..self.outline.chords.len() as u32).collect();
        (0..base * base)
            .map(|k| Cell {
                u: u0 + du * ((k / base) as f64 + 0.5),
                v: v0 + dv * ((k % base) as f64 + 0.5),
                du,
                dv,
                trim: CellTrim::Crossed(all.clone()),
            })
            .collect()
    }

    /// `cell` with the chords crossing it, or answered whole when none
    /// does.
    fn trimmed(&self, mut cell: Cell) -> Cell {
        let CellTrim::Crossed(among) = &cell.trim else {
            return cell;
        };
        let half = (0.5 * cell.du.abs(), 0.5 * cell.dv.abs());
        let crossing = self.outline.crossing(among, (cell.u, cell.v), half);
        cell.trim = if !crossing.is_empty() {
            CellTrim::Crossed(crossing.into())
        } else if self.outline.holds(cell.u, cell.v) {
            CellTrim::Inside
        } else {
            CellTrim::Outside
        };
        cell
    }
}

/// How a cell lies to its face's outline.
#[derive(Clone)]
enum CellTrim {
    /// These chords may cross it.
    Crossed(Rc<[u32]>),
    /// Whole inside the face.
    Inside,
    /// Whole outside it.
    Outside,
}

/// A chart cell by its middle and sides.
struct Cell {
    u: f64,
    v: f64,
    du: f64,
    dv: f64,
    trim: CellTrim,
}

impl Cell {
    /// Whether its halves still have middles of their own.
    fn divisible(&self) -> bool {
        self.u + 0.25 * self.du != self.u && self.v + 0.25 * self.dv != self.v
    }

    /// Push its halves across the longer side, its quarters where the
    /// sides (`along_u`, `along_v` in space) are within twice of each
    /// other.
    fn split(self, along_u: f64, along_v: f64, cells: &mut Vec<Self>) {
        let halves = |across: bool| if across { &[-0.25, 0.25][..] } else { &[0.0] };
        let (cut_u, cut_v) = (along_u >= 0.5 * along_v, along_v >= 0.5 * along_u);
        for &a in halves(cut_u) {
            for &b in halves(cut_v) {
                cells.push(Self {
                    u: self.u + a * self.du,
                    v: self.v + b * self.dv,
                    du: if cut_u { 0.5 * self.du } else { self.du },
                    dv: if cut_v { 0.5 * self.dv } else { self.dv },
                    trim: self.trim.clone(),
                });
            }
        }
    }
}

#[cfg(test)]
#[path = "winding_number_tests.rs"]
mod tests;
