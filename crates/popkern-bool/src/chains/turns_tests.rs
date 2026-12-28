use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::curve::CurveGeometry;
use popkern_core::geometry::{Point3, Vec3};

use super::TurnLine;

/// A chart of period 2 whose seam stands at u = 0.5 up to v = 1.
const LINE: TurnLine = TurnLine {
    u: 0.5,
    period: 2.0,
    seam: (0.0, 1.0),
};

/// Where a straight chart curve crosses it.
fn crossed(from: [f64; 2], to: [f64; 2]) -> Vec<[f64; 2]> {
    let [ax, ay] = from;
    let uv = CurveGeometry::Line {
        origin: Point3::new(ax, ay, 0.0),
        direction: Vec3::new(to[0] - ax, to[1] - ay, 0.0),
    }
    .to_nurbs_in_range((0.0, 1.0));
    LINE.crossings(&uv)
        .into_iter()
        .map(|t| [uv.point_at(t).x, uv.point_at(t).y])
        .collect()
}

#[test]
fn every_turn_passed_is_a_crossing_either_way() {
    let up = crossed([0.0, 3.0], [100.0, 3.0]);
    let mut down = crossed([100.0, 3.0], [0.0, 3.0]);
    down.reverse();
    assert_eq!((up.len(), down.len()), (50, 50));
    for (k, (a, b)) in up.iter().zip(&down).enumerate() {
        let u = 0.5 + 2.0 * k as f64;
        assert!((a[0] - u).abs() < 1e-9 && (b[0] - u).abs() < 1e-9);
    }
}

/// Over the seam itself the curve crosses an edge, which cuts it already.
#[test]
fn over_the_seam_it_is_the_edge_that_cuts() {
    assert!(crossed([0.0, 0.5], [1.0, 0.5]).is_empty());
    assert_eq!(crossed([0.0, 1.5], [1.0, 1.5]).len(), 1);
    // Ending on the line is passing no turn.
    assert!(crossed([0.0, 1.5], [0.5, 1.5]).is_empty());
}
