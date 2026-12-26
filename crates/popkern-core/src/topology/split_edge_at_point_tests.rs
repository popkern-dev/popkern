//! PK-1189: a closed edge splits at the point asked for, never its mirror
//! image. Its curve's ends are one point, so the curve's direction along
//! the half-edge is read as `split_edge` reads it.

use crate::geometry::Transform3;
use crate::geometry::curve::CurveEval;
use crate::tolerance::Tolerance;
use crate::topology::BRep;

#[test]
fn a_closed_edge_splits_where_asked() {
    let tol = Tolerance::default();
    let upright = BRep::cylinder(1.0, 2.0).unwrap();
    let flipped = upright
        .transform(&Transform3::rotation_x(std::f64::consts::PI))
        .unwrap();
    for body in [upright, flipped] {
        let closed: Vec<_> = body
            .edges
            .iter()
            .filter(|(_, e)| {
                let h = &body.half_edges[e.half_edge];
                h.origin == body.half_edges[h.next].origin
            })
            .map(|(e, _)| e)
            .collect();
        assert!(!closed.is_empty());
        for edge in closed {
            for (fraction, against) in
                [(0.125, false), (0.875, false), (0.125, true), (0.875, true)]
            {
                let mut b = body.clone();
                if against {
                    // The same circle run the other way, its mate its first
                    // fin: the curve runs the first fin's way.
                    let c = b.edges[edge].curve.clone().unwrap();
                    let n = c.geometry.to_nurbs_in_range((c.t_start, c.t_end));
                    let (a, z) = n.parameter_range();
                    let mut r = n.clone();
                    r.control_points.reverse();
                    r.weights.reverse();
                    r.knots = n.knots.iter().rev().map(|k| a + z - k).collect();
                    let (ws, we) = (a, z);
                    b.edges[edge].curve = Some(crate::geometry::curve::CurveOnEdge {
                        geometry: crate::geometry::curve::CurveGeometry::Nurbs(r),
                        t_start: ws,
                        t_end: we,
                    });
                    let first = b.edges[edge].half_edge;
                    b.edges[edge].half_edge = b.mate(first).unwrap();
                }
                let c = b.edges[edge].curve.clone().unwrap();
                let point = c
                    .geometry
                    .point_at(c.t_start + (c.t_end - c.t_start) * fraction);
                let split = b.split_edge_at_point(edge, point, &tol).unwrap();
                let landed = b.vertices[split.vertex].position.distance_to(&point);
                assert!(
                    landed < 1e-9,
                    "split at fraction {fraction} (against {against}) landed {landed:.3e} away"
                );
            }
        }
    }
}

/// A rim whose range starts any turn from the angle's own reading is split
/// where the point stands. Recorded failing state: `ParameterOutOfRange`
/// (imported STEP rims from π to 3π, PK-1468).
#[test]
fn a_rim_is_split_whatever_turn_its_range_lies_in() {
    use crate::geometry::CurveGeometry;
    use crate::geometry::curve::CurveOnEdge;
    use std::f64::consts::TAU;
    for turns in [-3.0, -1.0, 0.0, 1.0, 2.0] {
        let mut b = BRep::cylinder(0.5, 2.0).unwrap();
        let mut ends = b.edges.iter().map(|(e, d)| (e, b.edge_fins(e), d));
        let (rim, _, data) = ends
            .find(|(_, fins, _)| {
                let from = |h| b.half_edges[h].origin;
                b.fin_end(fins[0]) == Some(from(fins[0]))
            })
            .expect("a closed rim");
        let old = data.curve.clone().expect("its curve");
        let at = |f: f64| {
            old.geometry
                .point_at(old.t_start + (old.t_end - old.t_start) * f)
        };
        let (start, target) = (at(0.0), at(0.3));
        let center = start + (at(0.5) - start) * 0.5;
        let normal = (start - center).cross(&(at(0.25) - center)) * 4.0;
        let geometry = CurveGeometry::Circle {
            center,
            normal,
            radius: 0.5,
        };
        let own = |t: f64| geometry.point_at(t).distance_to(&start);
        let zero = (0..3600)
            .map(|k| f64::from(k) * TAU / 3600.0)
            .min_by(|a, b| own(*a).total_cmp(&own(*b)))
            .expect("an angle");
        let t_start = zero + TAU * turns;
        let curve = CurveOnEdge {
            geometry,
            t_start,
            t_end: t_start + TAU,
        };
        b.set_edge_curve(rim, Some(curve));
        let split = b
            .split_edge_at_point(rim, target, &Tolerance::default())
            .unwrap_or_else(|e| panic!("{turns} turns: {e}"));
        let made = b.vertices[split.vertex].position;
        assert!(made.distance_to(&target) < 1e-9, "{turns} turns: {made:?}");
    }
}
