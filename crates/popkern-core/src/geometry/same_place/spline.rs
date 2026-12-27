//! A bound on the gap of a spline surface from another surface.
//!
//! Over a cell of its knots a spline surface is a rational polynomial. Put
//! into a simple surface's equation it is a polynomial again, and written
//! in the Bernstein basis it lies between its smallest and largest
//! coefficient. Two spline surfaces are subtracted at like parameters: any
//! pairing of points bounds the distance, so a pairing that is a little off
//! only makes the bound wider. All in outward-rounded intervals.

#[path = "spline_net.rs"]
mod spline_net;

use popkern_math::interval::Interval;

use super::Area;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::nurbs_surface::NurbsSurface;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use spline_net::{Net, Patch, breaks, patch_over};

/// Cells looked at before the bound is given up.
const MAX_CELLS: usize = 1024;

/// A bound on the gap between the two over the area both cover, when one of
/// them is a spline surface and the bound comes out within `reach`.
pub(super) fn gap(a: &Area<'_>, b: &Area<'_>, within: &Aabb, reach: f64) -> Option<f64> {
    match (a.surface.as_nurbs(), b.surface.as_nurbs()) {
        (Some(x), Some(y)) => PAIRINGS
            .iter()
            .find_map(|pairing| nets_gap((x, a), y, *pairing, within, reach)),
        (Some(x), None) => simple_gap(x, a, b, within, reach),
        (None, Some(y)) => simple_gap(y, b, a, within, reach),
        (None, None) => None,
    }
}

/// How the second surface's parameters run against the first's.
#[derive(Debug, Clone, Copy)]
struct Pairing {
    /// The second's v runs along the first's u.
    swapped: bool,
    /// The second's u runs backwards.
    back_u: bool,
    /// The second's v runs backwards.
    back_v: bool,
}

const fn pairing(swapped: bool, back_u: bool, back_v: bool) -> Pairing {
    Pairing {
        swapped,
        back_u,
        back_v,
    }
}

const PAIRINGS: [Pairing; 8] = [
    pairing(false, false, false),
    pairing(false, true, false),
    pairing(false, false, true),
    pairing(false, true, true),
    pairing(true, false, false),
    pairing(true, true, false),
    pairing(true, false, true),
    pairing(true, true, true),
];

/// The widest of `bound` over the cells of `x`'s chart in the shared area,
/// each quartered until it is within `reach`.
fn over_cells(
    mut cells: Vec<[f64; 4]>,
    reach: f64,
    bound: impl Fn([f64; 4]) -> CellGap,
) -> Option<f64> {
    let mut widest: f64 = 0.0;
    let mut asked = 0;
    while let Some(cell) = cells.pop() {
        asked += 1;
        if asked > MAX_CELLS {
            return None;
        }
        match bound(cell) {
            CellGap::Elsewhere => {}
            CellGap::Within(gap) => widest = widest.max(gap),
            CellGap::Beyond => return None,
            CellGap::Loose => {
                let [u0, u1, v0, v1] = cell;
                let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
                if !(u0 < um && um < u1 && v0 < vm && vm < v1) {
                    return None;
                }
                cells.extend([
                    [u0, um, v0, vm],
                    [um, u1, v0, vm],
                    [u0, um, vm, v1],
                    [um, u1, vm, v1],
                ]);
            }
        }
    }
    debug_assert!(widest <= reach);
    Some(widest)
}

/// What one cell's bound says.
enum CellGap {
    /// The cell lies outside the shared area.
    Elsewhere,
    /// The gap is no more than this, within the reach.
    Within(f64),
    /// Somewhere in the cell the gap is surely past the reach.
    Beyond,
    /// The bound is too wide to tell.
    Loose,
}

fn told(gap: Interval, reach: f64) -> CellGap {
    if gap.hi() <= reach {
        CellGap::Within(gap.hi())
    } else if gap.lo() > reach {
        CellGap::Beyond
    } else {
        CellGap::Loose
    }
}

/// The gap of the spline `x` from the simple surface of `other`.
fn simple_gap(
    x: &NurbsSurface,
    own: &Area<'_>,
    other: &Area<'_>,
    within: &Aabb,
    reach: f64,
) -> Option<f64> {
    let cells = cells_of(
        breaks(x, true, own.window.0),
        breaks(x, false, own.window.1),
    );
    over_cells(cells, reach, |cell| {
        let centre = other.surface.anchor();
        let Some(patch) = patch_over(x, cell, centre) else {
            return CellGap::Loose;
        };
        if patch.misses(within, centre) {
            return CellGap::Elsewhere;
        }
        match distance(&patch, other.surface) {
            Some(gap) => told(gap, reach),
            None => CellGap::Loose,
        }
    })
}

/// An enclosure of the distances of the patch's points from `surface`; `None`
/// where the equation does not tell (beside a cone's tip, a torus with no
/// hole).
fn distance(patch: &Patch, surface: &SurfaceGeometry) -> Option<Interval> {
    let w = patch.w.hull();
    if w.lo() <= 0.0 {
        return None;
    }
    let point = Interval::point;
    // `equation / size`, both without their weights.
    let over =
        |equation: &Net, size: Interval| (size.lo() > 0.0).then(|| equation.hull().abs() / size);
    let squared = |n: &Net| n.times(n);
    let square_length = patch.square_length();
    match surface {
        SurfaceGeometry::Plane { normal, .. } => over(&patch.along(normal.normalized()?), w),
        SurfaceGeometry::Sphere { radius, .. } => {
            let r = point(radius.abs());
            let f = square_length.minus(&squared(&patch.w).scaled(r.sqr()));
            // |ρ² − r²| = |ρ − r| (ρ + r).
            let rho = (square_length.hull() / w.sqr()).sqrt();
            over(&f, w.sqr() * (rho + r))
        }
        SurfaceGeometry::Cylinder { axis, radius, .. } => {
            let r = point(radius.abs());
            let along = squared(&patch.along(axis.normalized()?));
            let across = square_length.minus(&along);
            let f = across.minus(&squared(&patch.w).scaled(r.sqr()));
            let rho = (non_negative(across.hull()) / w.sqr()).sqrt();
            over(&f, w.sqr() * (rho + r))
        }
        SurfaceGeometry::Cone {
            axis, half_angle, ..
        } => {
            let (sin, cos) = (
                Interval::sin(point(*half_angle)),
                Interval::cos(point(*half_angle)),
            );
            let along = squared(&patch.along(axis.normalized()?));
            let across = square_length.minus(&along);
            // (ρ cos − h sin)(ρ cos + h sin): the first is the distance.
            let f = across.scaled(cos.sqr()).minus(&along.scaled(sin.sqr()));
            let rho = (non_negative(across.hull()) / w.sqr()).sqrt();
            let h = (non_negative(along.hull()) / w.sqr()).sqrt();
            over(&f, w.sqr() * (rho * cos.abs() + h * sin.abs()))
        }
        SurfaceGeometry::Torus {
            axis,
            major_radius,
            minor_radius,
            ..
        } => {
            let (big, small) = (point(major_radius.abs()), point(minor_radius.abs()));
            let hole = big.sqr() - small.sqr();
            let along = squared(&patch.along(axis.normalized()?));
            let across = square_length.minus(&along);
            let ww = squared(&patch.w);
            // ((ρ − R)² + z² − r²)((ρ + R)² + z² − r²).
            let mean = square_length.plus(&ww.scaled(hole));
            let four = point(4.0) * big.sqr();
            let f = squared(&mean).minus(&across.times(&ww).scaled(four));
            let far = non_negative(square_length.hull()) / w.sqr() + hole;
            over(&f, w.sqr().sqr() * small * far)
        }
        SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => None,
    }
}

/// A square's enclosure without the part below zero rounding gave it.
fn non_negative(x: Interval) -> Interval {
    Interval::spanning(x.lo().max(0.0), x.hi().max(0.0))
}

/// The gap of two spline surfaces taken at like parameters.
fn nets_gap(
    (x, a): (&NurbsSurface, &Area<'_>),
    y: &NurbsSurface,
    pairing: Pairing,
    within: &Aabb,
    reach: f64,
) -> Option<f64> {
    use crate::geometry::surface::SurfaceEval;
    let (xu, xv) = x.parameter_range();
    let (yu, yv) = y.parameter_range();
    let (on_u, on_v) = if pairing.swapped { (yv, yu) } else { (yu, yv) };
    let (back_on_u, back_on_v) = if pairing.swapped {
        (pairing.back_v, pairing.back_u)
    } else {
        (pairing.back_u, pairing.back_v)
    };
    let to_u = Line::between(xu, on_u, back_on_u);
    let to_v = Line::between(xv, on_v, back_on_v);
    let cut = |own: Vec<f64>, other: Vec<f64>, line: Line| {
        let mut all = own.clone();
        let (lo, hi) = (own.first().copied()?, own.last().copied()?);
        all.extend(other.iter().map(|t| line.back(*t)));
        all.retain(|t| *t >= lo && *t <= hi);
        all.sort_by(f64::total_cmp);
        all.dedup_by(|p, q| (*p - *q).abs() <= (hi - lo) * 1e-12);
        Some(all)
    };
    let us = cut(
        breaks(x, true, a.window.0),
        breaks(y, !pairing.swapped, on_u),
        to_u,
    )?;
    let vs = cut(
        breaks(x, false, a.window.1),
        breaks(y, pairing.swapped, on_v),
        to_v,
    )?;
    over_cells(cells_of(us, vs), reach, |cell| {
        let [u0, u1, v0, v1] = cell;
        let centre = x.point_at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let like = [to_u.at(u0), to_u.at(u1), to_v.at(v0), to_v.at(v1)];
        let (Some(p), Some(q)) = (
            patch_over(x, cell, centre),
            spline_net::patch_like(y, like, pairing.swapped, centre),
        ) else {
            return CellGap::Loose;
        };
        if p.misses(within, centre) {
            return CellGap::Elsewhere;
        }
        let w = p.w.hull() * q.w.hull();
        if w.lo() <= 0.0 {
            return CellGap::Loose;
        }
        // Taken at like parameters the gap is only ever too wide, so a wide
        // one says nothing against the surfaces: another pairing may do.
        let gap = p.apart(&q) / w;
        if gap.hi() <= reach {
            CellGap::Within(gap.hi())
        } else if gap.lo() > reach {
            CellGap::Beyond
        } else {
            CellGap::Loose
        }
    })
}

/// A straight map of one parameter range onto another.
#[derive(Debug, Clone, Copy)]
struct Line {
    from: (f64, f64),
    onto: (f64, f64),
}

impl Line {
    fn between(from: (f64, f64), onto: (f64, f64), back: bool) -> Self {
        let onto = if back { (onto.1, onto.0) } else { onto };
        Self { from, onto }
    }

    fn at(self, t: f64) -> f64 {
        carry(t, self.from, self.onto)
    }

    fn back(self, t: f64) -> f64 {
        carry(t, self.onto, self.from)
    }
}

fn carry(t: f64, from: (f64, f64), onto: (f64, f64)) -> f64 {
    if t == from.0 {
        return onto.0;
    }
    if t == from.1 {
        return onto.1;
    }
    let s = (t - from.0) / (from.1 - from.0);
    onto.0 + s * (onto.1 - onto.0)
}

fn cells_of(us: Vec<f64>, vs: Vec<f64>) -> Vec<[f64; 4]> {
    us.windows(2)
        .flat_map(|u| vs.windows(2).map(move |v| [u[0], u[1], v[0], v[1]]))
        .collect()
}

impl SurfaceGeometry {
    /// The point a simple surface's equation is written about.
    fn anchor(&self) -> Point3 {
        match self {
            Self::Plane { origin, .. } | Self::Cylinder { origin, .. } => *origin,
            Self::Cone { apex, .. } => *apex,
            Self::Sphere { center, .. } | Self::Torus { center, .. } => *center,
            Self::Nurbs(_) | Self::Gregory(_) | Self::PolyhedralSpline(_) => {
                Point3::new(0.0, 0.0, 0.0)
            }
        }
    }
}

/// A direction's components.
fn components(v: &Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}
