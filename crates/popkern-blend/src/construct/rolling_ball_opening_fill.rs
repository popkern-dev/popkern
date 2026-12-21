//! The rolling ball's corner over any number of rounds (PK-1395): the
//! corner is carved along the balls' feet and filled with their spheres
//! and the cylinders the ball rolls between them.
//!
//! `CornerOpening` gives the balls at rest and the ridges joining them.
//! Each round ends on its ball's cross-section, an exact arc; where two
//! neighbouring rounds end at different balls, the face between them
//! keeps the ridge's rail, a straight line from foot to foot. The ring
//! carve cuts that boundary and merges what is inside it into one face.
//! Each ridge then splits it by the cross-section arcs at its two ends,
//! so every piece lies on one ball or one ridge and takes that surface.
//! Every seam is G1 by construction: the pieces share their normal along
//! the arcs and rails.
//!
//! The caller holds the model and restores it on any error.

use popkern_core::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use popkern_core::geometry::{CurveOnEdge, NurbsCurve, Point3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle, VertexHandle};
use std::collections::{BTreeMap, BTreeSet};

use crate::construct::setback_vertex_topology::{RingSide, carve_ring_sides};
use crate::fillet_surface::FilletSurfaceResult;
use crate::rolling_ball_corner::{
    Ball, face_of, loop_half_edges, round_sense, set_ball_surface, short_arc,
};
use crate::rolling_ball_opening::CornerOpening;

/// A piece of the filled corner.
pub(super) enum Piece {
    /// A patch of the ball at rest.
    Ball(FaceHandle, Point3),
    /// A strip of the cylinder the ball rolls along a ridge.
    Ridge(FaceHandle),
}

/// A foot: ball, support.
type Foot = (usize, usize);

/// Carve and fill the corner at `vertex`.
pub(super) fn fill_opening(
    brep: &mut BRep,
    vertex: VertexHandle,
    opening: &CornerOpening,
    rounds: &[FilletSurfaceResult],
    tolerance: &Tolerance,
) -> Result<Vec<Piece>, String> {
    let region = carve(brep, vertex, opening, rounds, tolerance)?;
    let (_, outward) =
        round_sense(brep, region).ok_or("the carved corner has no round neighbour")?;
    let faces = split_at_ridges(brep, region, opening)?;
    surface_pieces(brep, &faces, opening, outward)
}

/// Carve the corner along the rounds' end arcs and the ridges' rails.
fn carve(
    brep: &mut BRep,
    vertex: VertexHandle,
    opening: &CornerOpening,
    rounds: &[FilletSurfaceResult],
    tolerance: &Tolerance,
) -> Result<FaceHandle, String> {
    let n = opening.round_order.len();
    let at = brep
        .vertices
        .get(vertex)
        .ok_or("no corner vertex")?
        .position;
    // Per round its arc, then the rail on the support it shares with the
    // next round when that one ends at another ball.
    let mut curves: Vec<(Option<usize>, NurbsCurve)> = Vec::new();
    for k in 0..n {
        let (b, next) = (opening.end_ball[k], (k + 1) % n);
        let (from, to) = (opening.foot(b, k), opening.foot(b, next));
        let arc = arc_at(opening, b, [k, next], from, to)?;
        curves.push((
            Some(opening.round_order[k]),
            arc.geometry.to_nurbs_in_range((arc.t_start, arc.t_end)),
        ));
        let path = opening.path_on(next, b, opening.end_ball[next])?;
        if path.len() > 1 {
            let feet: Vec<Point3> = path.iter().map(|&b| opening.foot(b, next)).collect();
            curves.push((None, polyline(&feet)));
        }
    }
    let sides: Vec<RingSide<'_>> = curves
        .iter()
        .map(|(round, curve)| match round {
            Some(fillet_index) => RingSide::Arc {
                fillet_index: *fillet_index,
                curve,
            },
            None => RingSide::Bridge { curve },
        })
        .collect();
    let ring = carve_ring_sides(brep, vertex, at, &sides, rounds, tolerance)?;
    // A rail over several ridges turns at each ball between its ends.
    let rails = curves.iter().zip(&ring.side_edges);
    for ((_, curve), &edge) in rails.filter(|((round, _), _)| round.is_none()) {
        let turns = curve.control_points.len() - 2;
        let mut rest = edge;
        for k in 0..turns {
            // Equal knot spans: the next turn is a fixed share of the rest.
            let share = 1.0 / (turns + 1 - k) as f64;
            let split = brep
                .split_edge(rest, share)
                .map_err(|e| format!("rail split: {e}"))?;
            rest = split.edge_b;
        }
    }
    Ok(ring.blend_face)
}

/// The arc of ball `b`'s section from one foot to another, in the plane
/// through its centre and both feet.
fn arc_at(
    opening: &CornerOpening,
    b: usize,
    [s, t]: [usize; 2],
    from: Point3,
    to: Point3,
) -> Result<CurveOnEdge, String> {
    let normal = opening.supports[s]
        .normal
        .cross(&opening.supports[t].normal)
        .normalized()
        .ok_or("two parallel supports at one ball")?;
    short_arc(opening.balls[b].center, normal, opening.radius, from, to)
        .ok_or_else(|| "no short arc between a ball's feet".into())
}

/// A degree-one curve through `points`, its knots evenly spaced.
fn polyline(points: &[Point3]) -> NurbsCurve {
    let spans = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=spans).map(|k| k as f64 / spans as f64));
    knots.push(1.0);
    NurbsCurve {
        degree: 1,
        knots,
        control_points: points.to_vec(),
        weights: vec![1.0; points.len()],
    }
}

/// Split the carved region by each ridge's two end arcs. Returns every
/// piece with the balls its corners belong to.
fn split_at_ridges(
    brep: &mut BRep,
    region: FaceHandle,
    opening: &CornerOpening,
) -> Result<Vec<(FaceHandle, BTreeSet<usize>)>, String> {
    let feet = match_feet(brep, region, opening)?;
    let mut faces = vec![region];
    for ridge in &opening.ridges {
        let [s, t] = ridge.supports;
        for b in ridge.balls {
            let (vs, vt) = (
                *feet
                    .get(&(b, s))
                    .ok_or("a ridge's foot is not on the ring")?,
                *feet
                    .get(&(b, t))
                    .ok_or("a ridge's foot is not on the ring")?,
            );
            let (hs, ht) = faces
                .iter()
                .find_map(|&f| {
                    let hes = loop_half_edges(brep, f);
                    let of = |v| {
                        hes.iter()
                            .copied()
                            .find(|&h| brep.half_edges[h].origin == v)
                    };
                    Some((of(vs)?, of(vt)?))
                })
                .ok_or("a ridge's two feet share no piece of the corner")?;
            let made = brep
                .mef(hs, ht)
                .map_err(|e| format!("a ridge's end arc: {e}"))?;
            let arc = arc_at(opening, b, [s, t], opening.foot(b, s), opening.foot(b, t))?;
            brep.set_edge_curve(made.edge, Some(arc));
            faces.push(made.face);
        }
    }
    let ball_of: BTreeMap<VertexHandle, usize> = feet.iter().map(|(&(b, _), &v)| (v, b)).collect();
    Ok(faces
        .into_iter()
        .map(|f| {
            let balls = loop_half_edges(brep, f)
                .into_iter()
                .filter_map(|h| ball_of.get(&brep.half_edges[h].origin).copied())
                .collect();
            (f, balls)
        })
        .collect())
}

/// The ring vertex at each foot. The carve landed them within its own
/// band; each is put on its foot exactly.
fn match_feet(
    brep: &mut BRep,
    region: FaceHandle,
    opening: &CornerOpening,
) -> Result<BTreeMap<Foot, VertexHandle>, String> {
    let band = (1e-5 * opening.radius).max(100.0 * Tolerance::default().linear());
    let mut feet = BTreeMap::new();
    for he in loop_half_edges(brep, region) {
        let v = brep.half_edges[he].origin;
        let p = brep.vertices[v].position;
        let (d, foot) = opening
            .balls
            .iter()
            .enumerate()
            .flat_map(|(b, ball)| ball.touches.iter().map(move |&s| (b, s)))
            .map(|(b, s)| (opening.foot(b, s).distance_to(&p), (b, s)))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .ok_or("no feet")?;
        if d > band || feet.insert(foot, v).is_some() {
            return Err(format!("a ring vertex {d:.3e} off the nearest foot"));
        }
        brep.set_vertex_position(v, opening.foot(foot.0, foot.1));
    }
    let want: usize = opening.balls.iter().map(|b| b.touches.len()).sum();
    if feet.len() != want {
        return Err(format!("{} of {want} feet on the ring", feet.len()));
    }
    Ok(feet)
}

/// Give every piece its sphere or cylinder, every edge its exact arc or
/// line, and every face whose boundary changed fresh pcurves.
fn surface_pieces(
    brep: &mut BRep,
    faces: &[(FaceHandle, BTreeSet<usize>)],
    opening: &CornerOpening,
    outward: bool,
) -> Result<Vec<Piece>, String> {
    let mut touched: BTreeSet<FaceHandle> = BTreeSet::new();
    for (face, _) in faces {
        touched.insert(*face);
        for he in loop_half_edges(brep, *face) {
            exact_edge(brep, he, opening)?;
            let mate = brep.half_edges[he].mate().ok_or("an open corner")?;
            touched.insert(face_of(brep, mate).ok_or("a stale neighbour")?);
        }
    }
    for &f in &touched {
        for he in loop_half_edges(brep, f) {
            brep.set_fin_pcurve(he, None);
        }
        brep.remove_face_use_pcurves_on(f);
    }
    let mut pieces = Vec::with_capacity(faces.len());
    for (face, balls) in faces {
        let balls: Vec<usize> = balls.iter().copied().collect();
        match balls[..] {
            [b] => {
                let center = opening.balls[b].center;
                let probe = probe_on(brep, *face).ok_or("a piece without corners")?;
                let ball = Ball {
                    center,
                    radius: opening.radius,
                    rounds: opening.balls[b].touches.len(),
                };
                set_ball_surface(brep, *face, &ball, probe, outward);
                pieces.push(Piece::Ball(*face, center));
            }
            [a, b] => {
                let (from, to) = (opening.balls[a].center, opening.balls[b].center);
                let axis = (to - from).normalized().ok_or("a ridge of no length")?;
                // A cylinder's chart normal points away from its axis.
                brep.set_face_surface(
                    *face,
                    Some(SurfaceOnFace {
                        geometry: SurfaceGeometry::Cylinder {
                            origin: from,
                            axis,
                            radius: opening.radius,
                        },
                        orientation: outward,
                    }),
                );
                pieces.push(Piece::Ridge(*face));
            }
            _ => {
                return Err(format!(
                    "a piece of the corner lies on {} balls",
                    balls.len()
                ));
            }
        }
    }
    let touched: Vec<FaceHandle> = touched.into_iter().collect();
    brep.recompute_pcurves_for_lenient(&touched);
    Ok(pieces)
}

/// A vertex of `face`.
fn probe_on(brep: &BRep, face: FaceHandle) -> Option<Point3> {
    let he = *loop_half_edges(brep, face).first()?;
    Some(brep.vertices.get(brep.half_edges.get(he)?.origin)?.position)
}

/// The exact curve of a corner edge: the arc about the ball both its ends
/// rest at, or the rail between two balls' feet.
fn exact_edge(
    brep: &mut BRep,
    he: popkern_core::topology::HalfEdgeHandle,
    opening: &CornerOpening,
) -> Result<(), String> {
    let edge = brep.half_edges[he].edge;
    let first = brep.edges[edge].half_edge;
    let ends = [first, brep.half_edges[first].next]
        .map(|h| brep.vertices[brep.half_edges[h].origin].position);
    let foot = |p: &Point3| {
        opening
            .balls
            .iter()
            .enumerate()
            .flat_map(|(b, ball)| ball.touches.iter().map(move |&s| (b, s)))
            .min_by(|&(b, s), &(c, t)| {
                let d = |b, s| opening.foot(b, s).distance_to(p);
                d(b, s).total_cmp(&d(c, t))
            })
            .ok_or("no feet")
    };
    let ((a, s), (b, t)) = (foot(&ends[0])?, foot(&ends[1])?);
    let curve = if a == b {
        arc_at(opening, a, [s, t], ends[0], ends[1])?
    } else {
        CurveOnEdge::line_segment(ends[0], ends[1], Tolerance::default().linear())
            .ok_or("a rail of no length")?
    };
    brep.set_edge_curve(edge, Some(curve));
    Ok(())
}
