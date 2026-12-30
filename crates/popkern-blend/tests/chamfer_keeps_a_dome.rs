//! A chamfer leaves the edges it was not asked about as they were.

use popkern_blend::{ChamferKind, ChamferOptions, ChamferSpec, chamfer_edges};
use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::transform::Transform3;
use popkern_core::topology::{BRep, EdgeHandle};

/// The middle of an edge's curve.
fn middle(body: &BRep, edge: EdgeHandle) -> popkern_core::geometry::Point3 {
    let c = body.edges[edge].curve.as_ref().expect("a curve");
    c.geometry.point_at(0.5 * (c.t_start + c.t_end))
}

/// A pin with a domed end, its flat end chamfered: the dome's rim is two half
/// circles between the same two corners, and each stays the half it was. The
/// ball read as no surface the curve could lie on, so both were laid again
/// from the pin's wall and the ball, the lower one as a copy of the upper, and
/// `validate_all` refused the body (every pan and button head lost its dome to
/// the thread cut that followed).
#[test]
fn a_domed_pin_keeps_both_halves_of_its_rim() {
    let (radius, height, dome) = (0.004, 0.0031, 0.0058);
    let pin = BRep::cylinder(radius, height).expect("pin");
    let place = Transform3::translation(0.0, 0.0, dome)
        .compose(&Transform3::rotation_y(std::f64::consts::FRAC_PI_2));
    let ball = BRep::sphere(dome)
        .and_then(|b| b.transform(&place))
        .expect("ball");
    let head = boolean(BoolOperation::Intersection, pin, ball).expect("head");
    let foot = (head.edges.iter())
        .map(|(e, _)| e)
        .find(|&e| (middle(&head, e).z - height).abs() < 1e-9)
        .expect("the flat end's rim");
    let kept: Vec<_> = (head.edges.iter())
        .map(|(e, _)| e)
        .filter(|&e| middle(&head, e).y.abs() > 0.9 * radius)
        .map(|e| (e, middle(&head, e)))
        .collect();
    assert_eq!(kept.len(), 2, "the dome's rim is two halves");
    let spec = ChamferSpec {
        edge: foot,
        kind: ChamferKind::Equal(3e-4),
    };
    let served = chamfer_edges(&head, &[spec], &ChamferOptions::default())
        .expect("chamfer")
        .brep;
    for (edge, was) in kept {
        assert!(middle(&served, edge).distance_to(&was) < 1e-9, "{edge:?}");
    }
    assert!(served.validate_all().is_empty());
}
