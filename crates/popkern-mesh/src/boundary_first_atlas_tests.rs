//! Atlas assembly contracts.

use super::*;
use popkern_core::tolerance::Tolerance;

/// A ring's source names the segment leaving its sample: in an assembled
/// piece, a crossing sample's next segment runs along the row and has no
/// edge. Charged to the edge the crossing leaves along (its continuation
/// into the other piece), a split the band requested on a row segment
/// landed on a ball's seam inside the cap, and the slit meridian read a
/// row segment as a real-edge crossing.
#[test]
fn a_segment_along_a_row_carries_no_edge() {
    let brep = BRep::sphere(1.0).unwrap();
    let (_, face) = brep.faces.iter().next().unwrap();
    let on_face = face.surface.as_ref().unwrap();
    let (surface, orientation) = (&on_face.geometry, on_face.orientation);
    let (seam, _) = brep.edges.iter().next().unwrap();
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let cuts: Vec<Cut> = descriptor
        .singular_rows
        .iter()
        .filter(|row| row.kind == SingularKind::Chart)
        .map(|row| {
            cut_at(
                &descriptor,
                cap_row_at(&descriptor, surface, row, CAP_TURNS[0]).unwrap(),
            )
        })
        .collect();
    assert_eq!(cuts.len(), 2, "a ball has two chart singular rows");
    // The ball's seam pair: down one side from pole to pole across both
    // rows, up the other a period on, each sample on the seam edge.
    let (north, south) = (cuts[0].cap.singular.at, cuts[1].cap.singular.at);
    let rows = [cuts[0].cap.at, 0.5 * (north + south), cuts[1].cap.at];
    let p = cuts[0].period.unwrap();
    let mut vs = vec![north];
    vs.extend(rows);
    vs.push(south);
    let down: Vec<(f64, f64)> = vs.iter().map(|&v| (0.0, v)).collect();
    let up: Vec<(f64, f64)> = vs.iter().rev().map(|&v| (p, v)).collect();
    let uv: Vec<(f64, f64)> = down.into_iter().chain(up).collect();
    let n = uv.len();
    let ring = BoundaryRing {
        pos: uv.iter().map(|&(u, v)| surface.point_at(u, v)).collect(),
        sources: (0..n)
            .map(|i| (seam, i as f64 / n as f64, (i + 1) as f64 / n as f64))
            .collect(),
        uv,
    };
    let sides: Vec<Side> = ring.uv.iter().map(|&uv| side(&cuts, uv)).collect();
    assert!(sides.iter().filter(|s| matches!(s, Side::Row(_))).count() == 4);
    let pieces = assemble(
        &cuts,
        (std::slice::from_ref(&ring), &[sides]),
        (orientation, 0.01, None, &[0.5, 0.5]),
        (surface, &descriptor),
        &|_| false,
    )
    .or_else(|| {
        // The face lies left of its loop: the other winding when this
        // one is the complement.
        let mut ring = ring.clone();
        ring.uv.reverse();
        ring.pos.reverse();
        let sides: Vec<Side> = ring.uv.iter().map(|&uv| side(&cuts, uv)).collect();
        assemble(
            &cuts,
            (std::slice::from_ref(&ring), &[sides]),
            (orientation, 0.01, None, &[0.5, 0.5]),
            (surface, &descriptor),
            &|_| false,
        )
    })
    .expect("the ball's seam ring assembles into pieces");
    assert_eq!(pieces.len(), 3, "two caps and the band");
    let on_row = |uv: (f64, f64)| cuts.iter().any(|c| c.on_row(uv));
    for (piece, rings) in &pieces {
        for r in rings {
            let m = r.uv.len();
            for k in 0..m {
                if on_row(r.uv[k]) && on_row(r.uv[(k + 1) % m]) {
                    assert_eq!(
                        r.sources[k].0,
                        EdgeHandle::default(),
                        "{piece:?}: segment {k} runs along a row but names an edge"
                    );
                }
            }
        }
    }
}

/// A sliver at a ball's pole (a sample on the pole, two meridians and a
/// rim close to the pole row between them) holds neither cap's row of the
/// far pole: its ring's two steps to the pole sample are chords across
/// the chart, and read as boundary the longest of them put the parity
/// reference outside the sliver and the far row in the face, so the atlas
/// charted the sliver's complement and declined (SL-X 688, PK-1308).
/// Negative control: the ring without its pole sample unfolded reads the
/// far row in the face.
#[test]
fn a_sliver_at_a_pole_holds_no_row_of_the_far_pole() {
    let brep = BRep::sphere(1.0).unwrap();
    let (_, face) = brep.faces.iter().next().unwrap();
    let on_face = face.surface.as_ref().unwrap();
    let (surface, orientation) = (&on_face.geometry, on_face.orientation);
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let cuts: Vec<Cut> = descriptor
        .singular_rows
        .iter()
        .filter(|row| row.kind == SingularKind::Chart)
        .map(|row| {
            cut_at(
                &descriptor,
                cap_row_at(&descriptor, surface, row, CAP_TURNS[0]).unwrap(),
            )
        })
        .collect();
    // The pole at the row nearer v = π, the sliver below it.
    let (k_far, k_near) = if cuts[0].cap.singular.at < cuts[1].cap.singular.at {
        (0, 1)
    } else {
        (1, 0)
    };
    let pole = cuts[k_near].cap.singular.at;
    let toward = -cuts[k_near].toward_band;
    // Counter-clockwise in the chart about the sliver (the ball's face
    // lies left of its loops when its flag is set): the pole, down the
    // meridian at 3.4374, along the rim, up the meridian at 5.0082.
    let mut uv = vec![
        (3.4374, pole),
        (3.4374, pole - toward * 0.0116),
        (4.8227, pole - toward * 0.0312),
        (5.0082, pole - toward * 0.0612),
    ];
    if !orientation {
        uv.reverse();
    }
    let ring = |uv: Vec<(f64, f64)>| BoundaryRing {
        pos: uv.iter().map(|&(u, v)| surface.point_at(u, v)).collect(),
        sources: Vec::new(),
        uv,
    };
    let reach = Tolerance::default().linear();
    let sliver = [ring(uv.clone())];
    assert!(
        !parity::row_in_face_by_parity(
            &cuts[k_far],
            surface,
            (&sliver, &descriptor, reach),
            orientation
        ),
        "the far row lies outside the sliver"
    );
    // The pole left by one edge and entered by the next, a sample each,
    // the second at a longitude of its own: the same sliver.
    let mut twice = uv.clone();
    let at_pole = twice.iter().position(|q| q.1 == pole).unwrap();
    twice.insert(at_pole, (1.2, pole));
    let twice = [ring(twice)];
    assert!(
        !parity::row_in_face_by_parity(
            &cuts[k_far],
            surface,
            (&twice, &descriptor, reach),
            orientation
        ),
        "a pole visited by two samples is visited once"
    );
    // Negative control: no singular row to unfold (a descriptor of a
    // plane), the chords read as boundary.
    let plane = popkern_core::geometry::SurfaceGeometry::Plane {
        origin: popkern_core::geometry::Point3::new(0.0, 0.0, 0.0),
        normal: popkern_core::geometry::Vec3::new(0.0, 0.0, 1.0),
        u_axis: popkern_core::geometry::Vec3::new(1.0, 0.0, 0.0),
        v_axis: popkern_core::geometry::Vec3::new(0.0, 1.0, 0.0),
    };
    let flat = ChartDescriptor::of(&plane, &Tolerance::default());
    assert!(
        parity::row_in_face_by_parity(&cuts[k_far], surface, (&sliver, &flat, reach), orientation),
        "with the chords as boundary the far row reads in the face"
    );
}

/// A face far thinner than a thousandth of its sides, two arcs either side of
/// a meridian, holds neither cap's row. Recorded failing state: the reference
/// stepped over it, both rows read in the face, and the rest of the ball was
/// meshed in its place (corpus SB-V 16901).
#[test]
fn a_face_thinner_than_the_step_aside_holds_no_row() {
    let brep = BRep::sphere(1.0).unwrap();
    let (_, face) = brep.faces.iter().next().unwrap();
    let on_face = face.surface.as_ref().unwrap();
    let (surface, orientation) = (&on_face.geometry, on_face.orientation);
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let reach = Tolerance::default().linear();
    // Counter-clockwise in the chart: up its right side, down its left.
    let mut uv = vec![(2.0, 1.2), (2.0 + 1e-5, 1.5), (2.0, 1.8), (2.0 - 1e-5, 1.5)];
    if !orientation {
        uv.reverse();
    }
    let ring = [BoundaryRing {
        pos: uv.iter().map(|&(u, v)| surface.point_at(u, v)).collect(),
        sources: Vec::new(),
        uv,
    }];
    let rows = descriptor.singular_rows.iter();
    for row in rows.filter(|row| row.kind == SingularKind::Chart) {
        let cap = cap_row_at(&descriptor, surface, row, CAP_TURNS[0]).unwrap();
        let cut = cut_at(&descriptor, cap);
        let read =
            parity::row_in_face_by_parity(&cut, surface, (&ring, &descriptor, reach), orientation);
        assert!(!read, "the row at {}", row.at);
    }
}

/// A cap round a pole, bounded by its rim and both sides of the seam, holds
/// its own pole's row and not the far one's: the seam's longest segment lies
/// on its other side a period on, and that is no far side of the face
/// (corpus SL-X 10108162, whose ball was refused).
#[test]
fn a_cap_closed_along_its_seam_holds_its_own_row() {
    let brep = BRep::sphere(1.0).unwrap();
    let (_, face) = brep.faces.iter().next().unwrap();
    let on_face = face.surface.as_ref().unwrap();
    let (surface, orientation) = (&on_face.geometry, on_face.orientation);
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let reach = Tolerance::default().linear();
    let turn = std::f64::consts::TAU;
    // Counter-clockwise in the chart: from the pole at v = 0 round the rim,
    // the seam's sides a rounding off a period apart, either way.
    for off in [-1e-14, 1e-14] {
        let far = turn + off;
        let mut uv = vec![(0.0, 1.9), (0.0, 0.0), (far, 0.0), (far, 1.9)];
        uv.extend((1..24).map(|k| (turn * (1.0 - k as f64 / 24.0), 1.9)));
        if !orientation {
            uv.reverse();
        }
        let ring = [BoundaryRing {
            pos: uv.iter().map(|&(u, v)| surface.point_at(u, v)).collect(),
            sources: Vec::new(),
            uv,
        }];
        let rows = descriptor.singular_rows.iter();
        for row in rows.filter(|row| row.kind == SingularKind::Chart) {
            let cap = cap_row_at(&descriptor, surface, row, CAP_TURNS[0]).unwrap();
            let read = parity::row_in_face_by_parity(
                &cut_at(&descriptor, cap),
                surface,
                (&ring, &descriptor, reach),
                orientation,
            );
            assert_eq!(read, row.at < 1.0, "the row at {}", row.at);
        }
    }
}

/// A small circular ring of `n` samples on `surface`, the unit ball about
/// the origin, round the direction `(polar, azimuth)`, counter-clockwise
/// seen from outside (reversed for a hole's sense).
fn small_ring(
    surface: &SurfaceGeometry,
    (polar, azimuth): (f64, f64),
    (radius, n, reversed): (f64, usize, bool),
) -> BoundaryRing {
    use popkern_core::geometry::Vec3;
    let axis = Vec3::new(
        polar.sin() * azimuth.cos(),
        polar.sin() * azimuth.sin(),
        polar.cos(),
    );
    let e1 = Vec3::new(
        polar.cos() * azimuth.cos(),
        polar.cos() * azimuth.sin(),
        -polar.sin(),
    );
    let e2 = axis.cross(&e1);
    let pos: Vec<Point3> = (0..n)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            let a = if reversed { -a } else { a };
            Point3::new(0.0, 0.0, 0.0)
                + axis * radius.cos()
                + (e1 * a.cos() + e2 * a.sin()) * radius.sin()
        })
        .collect();
    BoundaryRing {
        uv: pos
            .iter()
            .map(|p| surface.closest_point(p).unwrap())
            .collect(),
        sources: vec![(EdgeHandle::default(), 0.0, 0.0); n],
        pos,
    }
}

/// The area the atlas meshes for a face of the unit ball's `surface`
/// bounded by `ring`, its flag set so the face lies left of the ring seen
/// from outside.
fn atlas_area(surface: &SurfaceGeometry, ring: BoundaryRing) -> Option<f64> {
    let brep = BRep::sphere(1.0).unwrap();
    let (face, _) = brep.faces.iter().next().unwrap();
    let uv = surface.closest_point(&Point3::new(0.6, 0.0, 0.8)).unwrap();
    let outward = surface
        .normal_at(uv.0, uv.1)
        .dot(&popkern_core::geometry::Vec3::new(0.6, 0.0, 0.8))
        > 0.0;
    let descriptor = ChartDescriptor::of(surface, &Tolerance::default());
    let options = TessellationOptions {
        chord_height: 1e-3,
        ..TessellationOptions::default()
    };
    let mesh = tessellate_on_atlas(
        &brep,
        face,
        (surface, outward),
        &[ring],
        (&descriptor, &options, PieceMeshing::Structured),
        &mut Vec::new(),
    )??;
    Some(
        mesh.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| mesh.vertices[i].position);
                0.5 * (b - a).cross(&(c - a)).length()
            })
            .sum(),
    )
}

/// A face whose one ring lies wholly inside a cap: the disc it bounds,
/// and the rest of the ball round it. Read by the band alone, the cap's
/// own row had no reference and stood out of the face while the far
/// cap's, whose band holds the ring, stood in it: the rest of the ball
/// was assembled without the row between (generated corpus PB-I 2026,
/// PK-1400). On the ball's analytic surface and its clamped NURBS, whose
/// band, its seam dissolved, is slit only where the chart's closure is
/// read as its period.
#[test]
fn a_ring_inside_a_cap_bounds_its_disc_or_the_rest_of_the_ball() {
    let sphere = SurfaceGeometry::Sphere {
        center: Point3::new(0.0, 0.0, 0.0),
        radius: 1.0,
        axis: popkern_core::geometry::Vec3::new(0.0, 0.0, 1.0),
    };
    let nurbs = SurfaceGeometry::Nurbs(sphere.to_nurbs());
    assert_eq!(
        ChartDescriptor::evaluation_periods_of(&nurbs),
        (None, None),
        "clamped: closed, evaluated without a period"
    );
    let whole = 4.0 * std::f64::consts::PI;
    for (name, surface) in [("sphere", &sphere), ("nurbs", &nurbs)] {
        for polar in [0.3, std::f64::consts::PI - 0.3] {
            // Azimuths off and across the chart's seam.
            for azimuth in [2.0, 0.0] {
                let at = |radius, reversed| {
                    atlas_area(
                        surface,
                        small_ring(surface, (polar, azimuth), (radius, 24, reversed)),
                    )
                };
                let disc = 2.0 * std::f64::consts::PI * (1.0 - 0.05f64.cos());
                let inside = at(0.05, false).expect("the disc meshes");
                assert!(
                    (inside - disc).abs() < 0.03 * disc,
                    "{name} at ({polar}, {azimuth}): disc {inside} for {disc}"
                );
                let rest = at(0.05, true).expect("the rest of the ball meshes");
                assert!(
                    (rest - (whole - disc)).abs() < 5e-3 * whole,
                    "{name} at ({polar}, {azimuth}): rest {rest} for {}",
                    whole - disc
                );
            }
        }
    }
}
