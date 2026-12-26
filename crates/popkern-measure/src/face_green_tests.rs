use super::*;
use popkern_core::geometry::Transform3;
use popkern_core::tolerance::Tolerance;
use std::f64::consts::PI;

/// `body`'s curved faces' boundary-integral areas, summed.
fn curved_area(body: &BRep) -> f64 {
    body.faces
        .keys()
        .filter_map(|f| boundary_integral_area(body, f))
        .sum()
}

#[test]
fn primitive_walls_match_their_closed_forms() {
    let tilt = Transform3::rotation_x(1.1).compose(&Transform3::rotation_z(0.7));
    let cases = [
        ("cylinder", BRep::cylinder(0.7, 1.3), 2.0 * PI * 0.7 * 1.3),
        ("cone", BRep::cone(1.0, 2.0), PI * 5.0_f64.sqrt()),
        ("sphere", BRep::sphere(0.5), PI),
    ];
    for (name, body, want) in cases {
        let body = body.expect("primitive");
        for (frame, b) in [
            ("home", body.clone()),
            ("tilted", body.transform(&tilt).expect("tilt")),
        ] {
            let got = curved_area(&b);
            assert!(
                (got - want).abs() < 1e-12 * want,
                "{name} {frame}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn a_reversed_face_flag_reads_the_same_area() {
    let mut ball = BRep::sphere(0.5).expect("sphere");
    // Turning the body inside out flips every flag and loop together.
    ball.reverse_body_orientation();
    let got = curved_area(&ball);
    assert!((got - PI).abs() < 1e-12 * PI, "{got}");
}

#[test]
fn planes_have_no_boundary_integral_here() {
    let cube = BRep::unit_cube().expect("cube");
    assert!(
        cube.faces
            .keys()
            .all(|f| boundary_integral_area(&cube, f).is_none())
    );
}

/// A torus face (R 1, r 0.3) rewired to the band its two loops
/// bound, each loop one half-edge carrying `pcurves[i]` and no 3D
/// curve.
fn torus_band(pcurves: [Pcurve; 2]) -> (BRep, FaceHandle) {
    let mut body = BRep::torus(1.0, 0.3).expect("torus");
    let face = body.faces.keys().next().expect("a face");
    let template = body.loops[body.faces[face].outer_loop].half_edge;
    let mut loops = Vec::new();
    for pc in pcurves {
        let mut edge = body.edges[body.half_edges[template].edge].clone();
        edge.curve = None;
        let e = body.edges.insert(edge);
        let mut he = body.half_edges[template].clone();
        (he.edge, he.pcurve) = (e, Some(pc));
        let h = body.half_edges.insert(he);
        let l = body.loops.insert(popkern_core::topology::Loop {
            half_edge: h,
            face,
            vertex: None,
        });
        let he = &mut body.half_edges[h];
        (he.next, he.prev, he.loop_) = (h, h, l);
        he.set_mate(h);
        body.edges[e].half_edge = h;
        loops.push(l);
    }
    body.faces[face].outer_loop = loops[0];
    body.faces[face].inner_loops = vec![loops[1]];
    (body, face)
}

/// PK-939: a band across the tube is bounded by two loops winding v,
/// `du = 0` along both; `−∮ G du` alone reads 0 (modulo the torus).
/// The winding term restores `2πrR·Δu`, on any branch of either loop.
/// A band around the axis winds u instead and needs no term.
#[test]
fn torus_bands_measure_their_winding_loops() {
    use std::f64::consts::TAU;
    let (r, big_r) = (0.3, 1.0);
    let across = |a: f64, b: f64, lift: f64| {
        [
            Pcurve::linear((b, lift), (b, lift + TAU), 0.0, 1.0),
            Pcurve::linear((a, TAU - lift), (a, -lift), 0.0, 1.0),
        ]
    };
    for (a, b, lift) in [
        (1.0, 2.5, 0.0),
        (4.0, 7.0, 0.0),
        (1.0, 2.5, TAU),
        (-0.5, 0.8, -2.0),
    ] {
        let (body, face) = torus_band(across(a, b, lift));
        let got = boundary_integral_area(&body, face).expect("area");
        let want = TAU * r * big_r * (b - a);
        assert!(
            (got - want).abs() < 1e-12 * want,
            "u in [{a}, {b}] lift {lift}: {got} vs {want}"
        );
    }
    let (c, d) = (0.4, 2.9);
    let around = [
        Pcurve::linear((0.0, c), (TAU, c), 0.0, 1.0),
        Pcurve::linear((TAU, d), (0.0, d), 0.0, 1.0),
    ];
    let (body, face) = torus_band(around);
    let got = boundary_integral_area(&body, face).expect("area");
    let want = TAU * r * (big_r * (d - c) + r * (d.psin() - c.psin()));
    assert!(
        (got - want).abs() < 1e-12 * want,
        "v in [{c}, {d}]: {got} vs {want}"
    );
}

/// The radial moment `∬ (r + R·cos v) dA` of a band round the ring's
/// outside, of its inner half (where the density changes sign), of a band
/// across the tube on any branch, and of the whole torus, whose third is
/// its volume: the area says how many whole tori the integral holds.
#[test]
fn torus_faces_measure_their_radial_moment() {
    use std::f64::consts::TAU;
    let (r, big_r) = (0.3_f64, 1.0_f64);
    let primitive = |v: f64| {
        r * (1.5 * r * big_r * v
            + (big_r * big_r + r * r) * v.psin()
            + 0.25 * r * big_r * (2.0 * v).psin())
    };
    let whole = 1.5 * TAU * TAU * r * r * big_r;
    for (c, d) in [(0.4, 2.9), (0.5 * PI, 1.5 * PI), (2.9, 3.4)] {
        let (body, face) = torus_band([
            Pcurve::linear((0.0, c), (TAU, c), 0.0, 1.0),
            Pcurve::linear((TAU, d), (0.0, d), 0.0, 1.0),
        ]);
        let got = radial_moment(&body, face).expect("moment");
        let want = TAU * (primitive(d) - primitive(c));
        assert!(
            (got - want).abs() < 1e-12 * whole,
            "v in [{c}, {d}]: {got} vs {want}"
        );
    }
    for (a, b, lift) in [(1.0, 2.5, 0.0), (4.0, 7.0, 0.0), (-0.5, 0.8, -2.0)] {
        let (body, face) = torus_band([
            Pcurve::linear((b, lift), (b, lift + TAU), 0.0, 1.0),
            Pcurve::linear((a, TAU - lift), (a, -lift), 0.0, 1.0),
        ]);
        let got = radial_moment(&body, face).expect("moment");
        let want = whole * (b - a) / TAU;
        assert!(
            (got - want).abs() < 1e-12 * whole,
            "u in [{a}, {b}]: {got} vs {want}"
        );
    }
    let body = BRep::torus(big_r, r).expect("torus");
    let got: f64 = body
        .faces
        .keys()
        .map(|f| radial_moment(&body, f).expect("moment"))
        .sum();
    assert!((got - whole).abs() < 1e-12 * whole, "{got} vs {whole}");
}

/// Viviani's common of a ball of radius 10 (poles on z, as built) and
/// a cylinder of radius 5 on x = 5, the ball first turned `turn` about
/// z: the poles stay on the curve, the rims of both caps running
/// through them.
fn viviani_common_poles_on_the_rim(turn: f64) -> BRep {
    let _tol = Tolerance::default();
    let ball = BRep::sphere(10.0)
        .and_then(|b| b.transform(&Transform3::rotation_z(turn)))
        .expect("ball");
    let rod = BRep::cylinder(5.0, 24.0)
        .and_then(|b| b.transform(&Transform3::rotation_z(PI)))
        .and_then(|b| b.transform(&Transform3::translation(5.0, 0.0, -12.0)))
        .expect("rod");
    popkern_bool::boolean(popkern_bool::BoolOperation::Intersection, ball, rod)
        .expect("Viviani's common")
}

/// Each cap of Viviani's common has the area R²(π − 2) with its rim
/// through a pole of the ball: an edge leaving the pole is integrated
/// along its curve, whose longitude there is the branch's limit, not
/// its pcurve's end (4e-7 off it), and the travel between them is
/// closed along the pole row, which bounds nothing. Closed at the
/// edge's far end, at the equator, it read each cap 1.9e-5 short
/// (PK-1169).
#[test]
fn a_cap_with_its_rim_through_a_pole_measures_its_closed_form() {
    let want = 100.0 * (PI - 2.0);
    for turn in [0.0, 0.7] {
        let body = viviani_common_poles_on_the_rim(turn);
        let caps: Vec<f64> = body
            .faces
            .iter()
            .filter(|(_, f)| {
                matches!(
                    f.surface.as_ref().map(|s| &s.geometry),
                    Some(SurfaceGeometry::Sphere { .. })
                )
            })
            .map(|(h, _)| boundary_integral_area(&body, h).expect("an area"))
            .collect();
        assert_eq!(caps.len(), 2, "turn {turn}");
        for a in caps {
            assert!(
                (a - want).abs() < 1e-9 * want,
                "turn {turn}: {a} for {want}"
            );
        }
    }
}

/// Loops enclosing no area to rounding bound a whole ring where they are its
/// seams and nothing where they are not. Recorded failing state: a face a
/// micron across, left beside a touch, read as the whole ring and doubled its
/// body's volume (PT-V 518).
#[test]
fn a_face_of_next_to_no_area_is_not_the_whole_ring() {
    let whole = 11.8;
    for tiny in [6e-13, 0.0, -6e-13] {
        assert_eq!(whole_surfaces(tiny, whole, || false), 0.0);
        assert_eq!(whole_surfaces(tiny, whole, || true), -1.0);
        assert_eq!(whole_surfaces(whole + tiny, whole, || true), 0.0);
    }
    assert_eq!(whole_surfaces(-0.25 * whole, whole, || false), -1.0);
    let ball = BRep::sphere(1.0).expect("sphere");
    assert!(ball.faces.keys().all(|f| bounded_by_seams(&ball, f)));
    let can = BRep::cylinder(1.0, 2.0).expect("cylinder");
    assert!(!can.faces.keys().any(|f| bounded_by_seams(&can, f)));
}
