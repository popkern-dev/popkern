//! Pole-side witness pins (PK-882).

use crate::geometry::Point3;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::topology::BRep;

fn line(u0: f64, v0: f64, u1: f64, v1: f64) -> crate::geometry::pcurve::Pcurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(u0, v0, 0.0), Point3::new(u1, v1, 0.0)],
        weights: vec![1.0, 1.0],
    }
    .into()
}

/// The cone as `BRep::cone` built it before PK-881: the cap canonical on
/// the base circle, the lateral pcurves laid for it, the cap chart
/// (x, y) — both base uses ran the rim backwards.
fn pre_pk881_cone() -> BRep {
    let mut cone = BRep::cone(1.0, 2.0).unwrap();
    let tau = std::f64::consts::TAU;
    let h = 2.0;
    let base = cone
        .edges
        .keys()
        .find(|&e| {
            let he = cone.edges[e].half_edge;
            cone.half_edges[he].origin
                == cone.half_edges[cone.half_edges[he].mate().unwrap_or_default()].origin
        })
        .unwrap();
    let lateral = cone.edges[base].half_edge;
    let cap = cone.half_edges[lateral].mate().unwrap_or_default();
    cone.edges[base].half_edge = cap;
    cone.half_edges[lateral].pcurve = Some(line(0.0, h, tau, h));
    let up = cone.half_edges[lateral].next;
    let down = cone.half_edges[up].next;
    cone.half_edges[up].pcurve = Some(line(tau, h, tau, 0.0));
    cone.half_edges[down].pcurve = Some(line(0.0, 0.0, 0.0, h));
    let cap_face = cone.loops[cone.half_edges[cap].loop_].face;
    if let Some(sof) = cone.faces[cap_face].surface.as_mut()
        && let SurfaceGeometry::Plane { v_axis, .. } = &mut sof.geometry
    {
        *v_axis = crate::geometry::Vec3::new(0.0, 1.0, 0.0);
    }
    cone
}

fn lateral_verdict(cone: &BRep) -> (Option<bool>, &'static str) {
    let audit = cone.audit_winding_honesty();
    let lateral = audit
        .iter()
        .find(|v| {
            matches!(
                cone.faces[v.face].surface.as_ref().map(|s| &s.geometry),
                Some(SurfaceGeometry::Cone { .. })
            )
        })
        .unwrap();
    (lateral.honest, lateral.reason)
}

#[test]
fn the_pole_side_witness_reads_the_cone_lateral() {
    let cone = BRep::cone(1.0, 2.0).unwrap();
    assert_eq!(
        lateral_verdict(&cone),
        (Some(true), "singular-side-witness")
    );
    assert!(cone.validate_winding_honesty_all().is_empty());
}

#[test]
fn the_pole_side_witness_flags_the_pre_pk881_cone() {
    let cone = pre_pk881_cone();
    assert_eq!(
        lateral_verdict(&cone),
        (Some(false), "singular-side-witness")
    );
    assert!(!cone.validate_winding_honesty_all().is_empty());
}

use super::{Stop, closes_as};

/// A clamped ball's piece round its lower pole that runs up past its
/// boundary's farthest point: the slit up `x = 1`, over a hump, down
/// `x = 0`, and the row at 0 between.
fn humped() -> Vec<Stop> {
    vec![
        Stop::At(1.0, 0.1),
        Stop::At(1.0, 0.3),
        Stop::At(0.9, 0.9),
        Stop::At(0.6, 0.95),
        Stop::At(0.55, 0.2),
        Stop::At(0.3, 0.2),
        Stop::At(0.0, 0.3),
        Stop::At(0.0, 0.1),
        Stop::Row {
            at: 0.0,
            back: true,
        },
    ]
}

/// One flag closes the loop, whichever way it runs and however its chart
/// is drawn.
#[test]
fn a_loop_through_one_row_closes_for_one_flag() {
    let run = humped();
    let mut back = run.clone();
    back[..8].reverse();
    for periods in [(Some(1.0), None), (None, None)] {
        assert!(closes_as(&run, periods, None, true) && !closes_as(&run, periods, None, false));
        assert!(closes_as(&back, periods, None, false) && !closes_as(&back, periods, None, true));
    }
}

/// A lune from pole to pole closes for either flag: it, or the rest.
#[test]
fn a_loop_through_both_rows_decides_nothing() {
    let lune = [
        Stop::At(0.3, 0.5),
        Stop::Row {
            at: 1.0,
            back: false,
        },
        Stop::At(0.0, 0.5),
        Stop::Row {
            at: 0.0,
            back: false,
        },
    ];
    let periods = (Some(1.0), None);
    assert!(closes_as(&lune, periods, None, true) && closes_as(&lune, periods, None, false));
}

/// A ball less two lobes meeting at its pole: the slit up `x = 1`, round
/// one lobe, down `x = 2`. Either flag closes it, the wrong one going more
/// than once round the pole, and is refused for that (BB-V 15059).
#[test]
fn the_wedges_at_a_pole_share_one_turn() {
    let row = |at: f64, back: bool| Stop::Row { at, back };
    let less_lobes = [
        Stop::At(1.0, 0.1),
        Stop::At(1.0, 0.88),
        Stop::At(1.03, 0.94),
        row(1.0, false),
        Stop::At(0.36, 0.87),
        Stop::At(0.42, 0.79),
        Stop::At(0.50, 0.87),
        row(1.0, false),
        Stop::At(0.89, 0.96),
        Stop::At(1.0, 0.88),
        Stop::At(1.0, 0.1),
        row(0.0, true),
    ];
    let periods = (Some(1.0), None);
    assert!(closes_as(&less_lobes, periods, None, false));
    assert!(!closes_as(&less_lobes, periods, None, true));
}

/// The side of the chart's cut a trim runs along says where its face is.
#[test]
fn a_trim_along_the_cut_has_its_face_on_the_charts_side() {
    use super::{Sample, cut_bears_out};
    use crate::geometry::chart::{Axis, ChartDescriptor};
    let ball = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: crate::geometry::Vec3::new(0.0, 0.0, 1.0),
    };
    let chart = ChartDescriptor::of(&ball, &crate::tolerance::Tolerance::default());
    let tau = std::f64::consts::TAU;
    let run = |u: f64, up: bool| -> Vec<Sample> {
        let v = if up { [0.5, 1.0] } else { [1.0, 0.5] };
        v.map(|v| Sample {
            uv: (u, v),
            edge: Default::default(),
            fin: Default::default(),
            row: None,
        })
        .into()
    };
    let read = |samples: &[Sample]| {
        [true, false].map(|left| cut_bears_out(samples, Axis::V, &chart, left))
    };
    assert_eq!(read(&run(tau, true)), [true, false]);
    assert_eq!(read(&run(tau, false)), [false, true]);
    assert_eq!(read(&run(0.0, true)), [false, true]);
    assert_eq!(read(&run(0.0, false)), [true, false]);
    assert_eq!(read(&run(1.0, true)), [false, false]);
}

/// A loop round a lens, a slit from it to each pole of its ball, bounds the
/// ball less the lens, on the side its winding says. Recorded failing
/// state: both flags closed, the wrong one on the ball and the lens again,
/// and a neighbour's vote served the lens for the ball (corpus ST-V 8872).
#[test]
fn a_lens_with_a_slit_to_each_pole_has_one_outside() {
    use super::{Stop, closes_as};
    use std::f64::consts::{PI, TAU};
    let at = |points: &[(f64, f64)]| -> Vec<Stop> {
        points.iter().map(|&(u, v)| Stop::At(u, v)).collect()
    };
    let lens = [(0.6, 1.0), (0.6, 1.8), (0.2, 1.6)];
    let mut turned = lens;
    turned.reverse();
    for (round, lens_left) in [(lens, true), (turned, false)] {
        let mut stops = at(&[(0.0, 2.0), (0.0, 1.0)]);
        stops.extend(at(&round));
        stops.extend(at(&[(0.0, 1.0), (0.0, 0.5)]));
        stops.push(Stop::Row {
            at: 0.0,
            back: true,
        });
        stops.extend(at(&[(0.0, 0.5), (0.0, 1.0), (0.0, 2.0)]));
        stops.push(Stop::Row { at: PI, back: true });
        let closes = |whole, left| closes_as(&stops, (Some(TAU), None), whole, left);
        let whole = Some(TAU * PI);
        assert!(closes(whole, !lens_left) && !closes(whole, lens_left));
        assert!(closes(None, lens_left), "told apart by the area alone");
    }
}
