use super::*;
use crate::constraint::Constraint;

/// A line held 10 long and 3 above the origin, beside an arc of radius 4
/// from 0.25 to 1.5 rad: scaled by 1e-3 the solved sketch is the same
/// shape a thousand times smaller, its angles kept.
#[test]
fn a_sketch_scales_its_lengths_and_keeps_its_angles() {
    let mut s = Sketch::new();
    let a = s.add_point(0.0, 3.0);
    let b = s.add_point(9.0, 3.5);
    s.add_line(a, b);
    s.add_constraint(Constraint::Distance(a, b, 10.0));
    s.add_constraint(Constraint::OrdinateY(a, 3.0));
    s.add_constraint(Constraint::OrdinateX(a, 0.0));
    s.add_constraint(Constraint::OrdinateY(b, 3.0));
    let arc = s.add_arc(20.0, 0.0, 4.0, 0.25, 1.5);
    s.solve().expect("solves");
    s.scale_lengths(1e-3).expect("scales");
    s.solve().expect("solves scaled");
    let (pa, pb) = (s.point_position(a).unwrap(), s.point_position(b).unwrap());
    assert!((pa.1 - 3e-3).abs() < 1e-12 && pa.0.abs() < 1e-12, "{pa:?}");
    assert!(
        ((pb.0 - pa.0).hypot(pb.1 - pa.1) - 10e-3).abs() < 1e-12,
        "{pb:?}"
    );
    let (cx, cy, r, a0, a1) = s.arc_params(arc).unwrap();
    assert!((cx - 20e-3).abs() < 1e-12 && cy.abs() < 1e-12 && (r - 4e-3).abs() < 1e-12);
    assert_eq!((a0, a1), (0.25, 1.5), "angles kept");
}

/// A dimension an expression drives declines, the sketch unchanged.
#[test]
fn a_sketch_with_dimension_expressions_declines() {
    let mut s = Sketch::new();
    let a = s.add_point(0.0, 0.0);
    let b = s.add_point(5.0, 0.0);
    let d = s.add_constraint(Constraint::Distance(a, b, 5.0));
    s.set_dimension_expression(d, crate::expression::Expression::Literal(5.0))
        .expect("expression");
    let before = s.point_position(b);
    assert_eq!(
        s.scale_lengths(1e-3),
        Err(ScaleError::DimensionExpressions { count: 1 })
    );
    assert_eq!(s.point_position(b), before);
}
