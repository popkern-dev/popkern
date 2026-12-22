//! A body's extent holds the body, and the size box reads it.

use super::*;
use crate::geometry::Transform3;
use popkern_math::PortableMath;

/// Every edge and surface point of `body` sampled inside its extent,
/// and the extent no more than `slack` of its size too wide.
fn holds(name: &str, body: &BRep, want: ([f64; 3], [f64; 3]), slack: f64) {
    let extent = body.extent_box().expect("extent");
    let (lo, hi) = (extent.min, extent.max);
    for (got, want) in [lo.x, lo.y, lo.z].iter().zip(want.0) {
        assert!(
            *got <= want + 1e-12 && *got >= want - slack,
            "{name}: {got} for {want}"
        );
    }
    for (got, want) in [hi.x, hi.y, hi.z].iter().zip(want.1) {
        assert!(
            *got >= want - 1e-12 && *got <= want + slack,
            "{name}: {got} for {want}"
        );
    }
    for edge in body.edges.values() {
        let Some(curve) = &edge.curve else { continue };
        for k in 0..=32 {
            let t = curve.t_start + (curve.t_end - curve.t_start) * f64::from(k) / 32.0;
            let p = curve.geometry.point_at(t);
            assert!(
                p.x >= lo.x - 1e-12
                    && p.x <= hi.x + 1e-12
                    && p.y >= lo.y - 1e-12
                    && p.y <= hi.y + 1e-12
                    && p.z >= lo.z - 1e-12
                    && p.z <= hi.z + 1e-12,
                "{name}: {p:?} outside its extent"
            );
        }
    }
}

#[test]
fn an_extent_holds_what_bulges_past_the_vertices() {
    holds(
        "cube",
        &BRep::unit_cube().unwrap(),
        ([0.0; 3], [1.0; 3]),
        1e-12,
    );
    // One vertex per rim: the vertices alone span nothing in x and y.
    let rod = BRep::cylinder(2.0, 5.0).unwrap();
    holds("rod", &rod, ([-2.0, -2.0, 0.0], [2.0, 2.0, 5.0]), 1e-12);
    holds(
        "ball",
        &BRep::sphere(3.0).unwrap(),
        ([-3.0; 3], [3.0; 3]),
        1e-12,
    );
    let ring = BRep::torus(4.0, 1.0).unwrap();
    holds("ring", &ring, ([-5.0, -5.0, -1.0], [5.0, 5.0, 1.0]), 1e-12);
    let cone = BRep::cone(2.0, 3.0).unwrap();
    holds("cone", &cone, ([-2.0, -2.0, 0.0], [2.0, 2.0, 3.0]), 1e-12);
}

#[test]
fn a_faces_extent_is_its_own() {
    let rod = BRep::cylinder(2.0, 5.0).unwrap();
    let flat = rod
        .faces
        .keys()
        .filter_map(|f| rod.face_extent_box(f))
        .filter(|b| (b.max.z - b.min.z).abs() < 1e-12)
        .count();
    assert_eq!(flat, 2, "each cap is as thin as its plane");
}

/// A part's own size decides, not its surfaces': the cone of a slightly
/// drafted rod has its apex kilometres away, off the face.
#[test]
fn a_surface_reaching_past_its_face_does_not_count() {
    let mut rod = BRep::cylinder(0.5, 1.0).unwrap();
    let wall = rod
        .faces
        .iter()
        .find(|(_, f)| {
            matches!(
                f.surface.as_ref().map(|s| &s.geometry),
                Some(SurfaceGeometry::Cylinder { .. })
            )
        })
        .map(|(h, _)| h)
        .unwrap();
    // The wall as the cone it is within 1e-4 of: 0.01 degrees, its apex
    // 2.9 km up the axis, its rims read in the cone's own chart.
    let half_angle = 0.01f64.to_radians();
    let up = 0.5 / half_angle.ptan();
    let cone = SurfaceGeometry::Cone {
        apex: Point3::new(0.0, 0.0, up),
        axis: Vec3::new(0.0, 0.0, -1.0),
        half_angle,
    };
    let fins: Vec<_> = rod
        .half_edges
        .iter()
        .filter(|(_, h)| rod.loops[h.loop_].face == wall)
        .map(|(h, _)| h)
        .collect();
    let mut surface = rod.faces[wall].surface.clone().unwrap();
    surface.geometry = cone;
    rod.set_face_surface(wall, Some(surface));
    for fin in fins {
        rod.set_fin_pcurve(fin, None);
    }
    rod.recompute_pcurves_where_missing().unwrap();
    assert!(rod.outside_size_box().is_none(), "{:?}", rod.extent_box());
}

/// A body reads outside once any part of it passes 500 m, a bulge no
/// vertex marks included.
#[test]
fn the_size_box_reads_the_whole_extent() {
    let half = crate::resolution::SIZE_BOX_HALF;
    let at = |body: BRep, x: f64| {
        // Built with the check off: a transform refuses a body past the box.
        crate::mechanism::with_disabled(&[crate::mechanism::Mechanism::SizeBox], || {
            body.transform(&Transform3::translation(x, 0.0, 0.0))
                .unwrap()
        })
    };
    assert!(
        at(BRep::unit_cube().unwrap(), half - 1.0)
            .outside_size_box()
            .is_none()
    );
    assert!(
        at(BRep::unit_cube().unwrap(), half)
            .outside_size_box()
            .is_some()
    );
    let ball = || BRep::sphere(1.0).unwrap();
    assert!(at(ball(), half - 1.0).outside_size_box().is_none());
    assert!(at(ball(), half - 0.5).outside_size_box().is_some());
    assert!(BRep::new().outside_size_box().is_none());
}

/// An edge counts by the part of its curve it uses. A thread's runout
/// leaves nearly straight edges, arcs of circles hundreds of times the
/// bolt's size: read whole, a 6 m thread reached 1.9 km and was refused.
#[test]
fn a_nearly_straight_edge_counts_by_its_own_part() {
    use crate::geometry::analytic_curves::circle_basis;
    let mut cube = BRep::unit_cube().unwrap();
    let edge = cube.edges.keys().next().unwrap();
    let normal = Vec3::Z;
    let (u, v) = circle_basis(normal);
    let (radius, half) = (1.0e3, 0.5e-3);
    // One metre long, its middle at the cube's own.
    let center = Point3::new(0.5, 0.5, 0.5) - u * radius;
    let conics = [
        CurveGeometry::Circle {
            center,
            normal,
            radius,
        },
        CurveGeometry::Arc {
            center,
            normal,
            radius,
            start_angle: -half,
            end_angle: half,
        },
        CurveGeometry::Ellipse {
            center,
            u_basis: u * radius,
            v_basis: v * radius,
            start_angle: -half,
            end_angle: half,
        },
        CurveGeometry::Hyperbola {
            center,
            semi_major: u * radius,
            semi_minor: v * radius,
            t_start: -half,
            t_end: half,
        },
        CurveGeometry::Parabola {
            vertex: center + u * radius,
            linear: v * radius,
            quadratic: u * (-0.5 * radius),
            t_start: -half,
            t_end: half,
        },
    ];
    for geometry in conics {
        let mut curve = cube.edges[edge].curve.clone().unwrap();
        (curve.t_start, curve.t_end) = (-half, half);
        curve.geometry = geometry;
        let name = format!("{:?}", curve.geometry);
        cube.set_edge_curve(edge, Some(curve));
        holds(&name, &cube, ([0.0; 3], [1.0; 3]), 1e-3);
    }
}
