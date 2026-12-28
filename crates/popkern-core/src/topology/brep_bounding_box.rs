//! The tight box of a body: what it measures, not what surely holds it.
//!
//! [`BRep::extent_box`] answers a safety question, so a free-form curve or
//! face counts there by its control net, which stands off it. Here each
//! counts by where a coordinate turns on it: a curve's between two stations
//! where the coordinate's derivative changes sign, a face's at a station no
//! neighbour passes, climbed from there. Everything else is the extent's own
//! closed form. A face's turning point counts only where its trims hold it.

use crate::geometry::curve::CurveOnEdge;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::topology::{BRep, FaceHandle};
use crate::validation::FaceUvContainment;

/// Stations in a knot span: a cubic's coordinate turns at most twice in one.
const PER_SPAN: usize = 8;
/// Stations each way over a face of no knots (a Gregory cap).
const WITHOUT_KNOTS: usize = 32;
/// Halvings that find a turn, to the last bit of the parameter.
const HALVINGS: usize = 60;
/// Steps of a climb; each about doubles the digits once near the top.
const CLIMB: usize = 40;

const AXES: [fn(Vec3) -> f64; 3] = [|v| v.x, |v| v.y, |v| v.z];

/// A place as the vector to it.
fn from_origin(p: Point3) -> Vec3 {
    Vec3::new(p.x, p.y, p.z)
}

impl BRep {
    /// The body's bounding box: the least one along the axes that holds
    /// every edge and face, `None` for an empty body.
    pub fn bounding_box(&self) -> Option<Aabb> {
        self.extent(super::brep_extent::Reach::Turns)
    }

    /// Where a coordinate turns on the free-form `face` past `reached`, the
    /// points its boundary reaches.
    pub(super) fn face_turns(
        &self,
        face: FaceHandle,
        surface: &SurfaceGeometry,
        reached: &mut Vec<Point3>,
    ) {
        let (us, vs) = stations(surface);
        let grid: Vec<Vec<Vec3>> = us
            .iter()
            .map(|&u| {
                vs.iter()
                    .map(|&v| from_origin(surface.point_at(u, v)))
                    .collect()
            })
            .collect();
        for axis in AXES {
            for sign in [1.0, -1.0] {
                let height = |p: Vec3| sign * axis(p);
                let mut best = reached
                    .iter()
                    .map(|p| height(from_origin(*p)))
                    .fold(f64::NEG_INFINITY, f64::max);
                for (i, row) in grid.iter().enumerate() {
                    for (j, p) in row.iter().enumerate() {
                        let here = height(*p);
                        let Some(drop) = least_drop(&grid, (i, j), &height) else {
                            continue;
                        };
                        // The top stands over a station by no more than the
                        // station does over what lies around it.
                        if here + drop <= best {
                            continue;
                        }
                        let (u, v) = climb(surface, (us[i], vs[j]), (&us, &vs), &|d| height(d));
                        let top = surface.point_at(u, v);
                        if height(from_origin(top)) > best
                            && self.face_uv_trim_containment(face, surface, u, v)
                                != Some(FaceUvContainment::Outside)
                        {
                            best = height(from_origin(top));
                            reached.push(top);
                        }
                    }
                }
            }
        }
    }
}

/// The points where a coordinate of `curve`, along `nurbs`, turns inside
/// `window`.
pub(super) fn curve_turns(
    curve: &CurveOnEdge,
    nurbs: &NurbsCurve,
    window: (f64, f64),
    out: &mut Vec<Point3>,
) {
    use crate::geometry::curve::CurveEval as _;
    let at = spread(&nurbs.knots, window);
    out.extend(
        [window.0, window.1]
            .into_iter()
            .map(|t| curve.geometry.point_at(t)),
    );
    for axis in AXES {
        let slope = |t: f64| axis(curve.geometry.derivative_at(t, 1));
        for pair in at.windows(2) {
            let (mut lo, mut hi) = (pair[0], pair[1]);
            let rising = slope(lo) > 0.0;
            if (slope(hi) > 0.0) == rising {
                continue;
            }
            for _ in 0..HALVINGS {
                let mid = 0.5 * (lo + hi);
                if (slope(mid) > 0.0) == rising {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(curve.geometry.point_at(0.5 * (lo + hi)));
        }
    }
}

/// The parameters a face is read at, each way.
fn stations(surface: &SurfaceGeometry) -> (Vec<f64>, Vec<f64>) {
    let (u, v) = surface.parameter_range();
    match surface {
        SurfaceGeometry::Nurbs(n) => (spread(&n.knots_u, u), spread(&n.knots_v, v)),
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Cylinder { .. }
        | SurfaceGeometry::Sphere { .. }
        | SurfaceGeometry::Cone { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => {
            let even = |(lo, hi): (f64, f64)| {
                (0..=WITHOUT_KNOTS)
                    .map(|k| lo + (hi - lo) * k as f64 / WITHOUT_KNOTS as f64)
                    .collect()
            };
            (even(u), even(v))
        }
    }
}

/// Stations over `window`, some in every span between `knots`.
fn spread(knots: &[f64], (lo, hi): (f64, f64)) -> Vec<f64> {
    let mut ends = vec![lo];
    ends.extend(knots.iter().copied().filter(|k| *k > lo && *k < hi));
    ends.push(hi);
    ends.dedup();
    let mut at: Vec<f64> = ends
        .windows(2)
        .flat_map(|w| {
            let (a, b) = (w[0], w[1]);
            (0..PER_SPAN).map(move |k| a + (b - a) * k as f64 / PER_SPAN as f64)
        })
        .collect();
    at.push(hi);
    at
}

/// How far a station stands over the highest drop around it, `None` where a
/// neighbour stands higher.
fn least_drop(
    grid: &[Vec<Vec3>],
    (i, j): (usize, usize),
    height: &impl Fn(Vec3) -> f64,
) -> Option<f64> {
    let here = height(grid[i][j]);
    let mut drop = 0.0_f64;
    for row in &grid[i.saturating_sub(1)..(i + 2).min(grid.len())] {
        for p in &row[j.saturating_sub(1)..(j + 2).min(row.len())] {
            let down = here - height(*p);
            if down < 0.0 {
                return None;
            }
            drop = drop.max(down);
        }
    }
    Some(drop)
}

/// The top of `height` over `surface` near `from`, inside the stations:
/// Newton's step where the height is rounded there, up the slope where it is
/// not, halved until it climbs.
fn climb(
    surface: &SurfaceGeometry,
    from: (f64, f64),
    (us, vs): (&[f64], &[f64]),
    height: &dyn Fn(Vec3) -> f64,
) -> (f64, f64) {
    let within = |x: f64, at: &[f64]| x.clamp(at[0], at[at.len() - 1]);
    let (mut u, mut v) = from;
    let mut top = height(from_origin(surface.point_at(u, v)));
    for _ in 0..CLIMB {
        let (su, sv) = surface.first_partials(u, v);
        let (gu, gv) = (height(su), height(sv));
        let huu = height(surface.second_partial_uu(u, v));
        let huv = height(surface.second_partial_uv(u, v));
        let hvv = height(surface.second_partial_vv(u, v));
        let det = huu * hvv - huv * huv;
        let rounded = huu < 0.0 && det > 0.0;
        let (du, dv) = if rounded {
            ((huv * gv - hvv * gu) / det, (huv * gu - huu * gv) / det)
        } else {
            let cell = |at: &[f64]| (at[at.len() - 1] - at[0]) / (at.len() - 1) as f64;
            let (cu, cv) = (cell(us), cell(vs));
            let steep = (gu * cu).abs().max((gv * cv).abs());
            if steep == 0.0 {
                break;
            }
            (cu * (gu * cu) / steep, cv * (gv * cv) / steep)
        };
        let climbed = (0..HALVINGS).find_map(|k| {
            let part = 0.5_f64.powi(k as i32);
            let at = (within(u + du * part, us), within(v + dv * part, vs));
            let h = height(from_origin(surface.point_at(at.0, at.1)));
            (h > top).then_some((at, h))
        });
        let Some((at, h)) = climbed else { break };
        ((u, v), top) = (at, h);
    }
    (u, v)
}

#[cfg(test)]
#[path = "brep_bounding_box_tests.rs"]
mod tests;
