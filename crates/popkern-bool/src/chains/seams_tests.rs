use super::with_seam_crossings;
use popkern_core::geometry::curve::{CurveEval as _, CurveGeometry};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

/// A ball and an upright rod through its side, meeting in one ring that
/// crosses the ball's seam: with the solver's hits thrown away, the seam's
/// come back from the records, at the places the solver had.
#[test]
fn a_seams_crossings_come_back_from_the_records() {
    let ball = BRep::sphere(2.0).expect("ball");
    let turn = Transform3::rotation_z(0.03);
    let ball = ball.transform(&turn).expect("turned");
    let rod = BRep::cylinder(0.7, 6.0)
        .and_then(|r| r.transform(&Transform3::translation(1.2, 0.0, -3.0)))
        .expect("rod");
    let tolerance = Tolerance::default();
    let ix = crate::intersect::find_intersections(&ball, &rod, &tolerance).expect("they meet");
    let on_seam = |hits: &[super::EdgeFaceHit]| {
        let mut heights: Vec<f64> = hits
            .iter()
            .filter(|h| {
                h.edge_of_a && super::faces_of_edge(&ball, h.edge).is_some_and(|(f, g)| f == g)
            })
            .map(|h| h.point.z)
            .collect();
        heights.sort_by(f64::total_cmp);
        heights
    };
    let solved = on_seam(&ix.edge_face_hits);
    assert!(!solved.is_empty(), "the ball's seam meets the rod");
    let from_records = with_seam_crossings(Vec::new(), &ix.records, (&ball, &rod), &tolerance);
    let read = on_seam(&from_records);
    assert_eq!(read.len(), solved.len());
    for (r, s) in read.iter().zip(&solved) {
        assert!((r - s).abs() < 1e-8, "{r} against {s}");
    }
    // Known already, they are not given twice.
    let again = with_seam_crossings(from_records, &ix.records, (&ball, &rod), &tolerance);
    assert_eq!(on_seam(&again), read);
}

/// A ring with one of its knots on the seam crosses it there: a station that
/// stands on the seam is on neither side of it.
#[test]
fn a_ring_with_a_knot_on_the_seam_crosses_it() {
    let rod = BRep::cylinder(0.3, 2.0).expect("rod");
    let (edge, face) = super::seams(&rod)[0];
    let seam = super::Laid::of(&rod, edge, face).expect("a seam");
    let ring = CurveGeometry::Circle {
        center: Point3::new(0.0, 0.0, 0.7),
        normal: Vec3::new(0.0, 0.0, 1.0),
        radius: 0.3,
    };
    for turn in [0.0, 0.1] {
        let ring = ring.to_nurbs_in_range((turn, turn + std::f64::consts::TAU));
        let at = seam.crossings(&ring, 1e-8);
        let at: Vec<f64> = at.iter().map(|&t| seam.curve.point_at(t).z).collect();
        assert!(at.len() == 1 && (at[0] - 0.7).abs() < 1e-9, "{at:?}");
    }
}

/// A curve that dips over a line and comes back between two of its stations
/// crosses it twice; one that stops short of it by as little does not.
#[test]
fn a_dip_over_the_seam_between_two_stations_is_two_crossings() {
    use popkern_core::geometry::nurbs_curve::NurbsCurve;
    use popkern_core::geometry::surface::SurfaceGeometry;
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let line = CurveGeometry::Line {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vec3::new(1.0, 0.0, 0.0),
    };
    let seam = super::Laid::on(&floor, &line, (-3.0, 3.0));
    for (deeper, crossings) in [(1e-6, 2), (-1e-6, 0)] {
        // Touches the line at t = 1 / (1 + sqrt 2) with nothing added.
        let middle = -std::f64::consts::SQRT_2 * (1.0 + deeper);
        let dip = NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: [(-2.0, 1.0), (0.0, middle), (2.0, 2.0)]
                .map(|(x, y)| Point3::new(x, y, 0.0))
                .to_vec(),
            weights: vec![1.0; 3],
        };
        let at = seam.crossings(&dip, 1e-8);
        assert_eq!(at.len(), crossings, "{deeper}: {at:?}");
    }
}
