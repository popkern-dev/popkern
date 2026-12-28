use crate::euler::EulerError;
use crate::geometry::Point3;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::topology::{BRep, FaceHandle};

fn line(p: [f64; 2], q: [f64; 2]) -> CurveOnEdge {
    let [p, q] = [p, q].map(|[x, y]| Point3::new(x, y, 1.0));
    CurveOnEdge {
        geometry: CurveGeometry::Line {
            origin: p,
            direction: q - p,
        },
        t_start: 0.0,
        t_end: 1.0,
    }
}

fn cube() -> (BRep, FaceHandle) {
    let cube = BRep::unit_cube().expect("cube");
    let mut tops = cube.faces.keys().filter(|&f| {
        cube.face_outer_loop_positions(f)
            .iter()
            .all(|p| (p.z - 1.0).abs() < 1e-12)
    });
    let top = tops.next().expect("top");
    (cube, top)
}

/// From the middle of one edge to the middle of the one opposite.
#[test]
fn ends_on_edges_part_the_face() {
    let (mut cube, top) = cube();
    let made = cube
        .imprint_curve(&[top], &line([0.5, 0.0], [0.5, 1.0]))
        .expect("imprinted")
        .expect("an edge");
    assert_eq!(made.face, top);
    assert_eq!(cube.vertices.len(), 10);
    // Of the two faces now there, the next runs across the new one.
    let pieces = [top, made.new_face.expect("parted")];
    for x in [0.25, 0.75] {
        let again = cube.imprint_curve(&pieces, &line([0.5, 0.5], [x, 0.5]));
        assert!(again.expect("imprinted").is_some());
    }
    assert!(cube.validate_all().is_empty());
}

/// Two slits joined by a third curve are one hole.
#[test]
fn a_curve_joins_two_holes() {
    let (mut cube, top) = cube();
    for x in [0.25, 0.75] {
        let slit = line([x, 0.25], [x, 0.75]);
        assert!(cube.imprint_curve(&[top], &slit).expect("slit").is_some());
    }
    assert_eq!(cube.faces[top].inner_loops.len(), 2);
    let between = line([0.25, 0.25], [0.75, 0.25]);
    cube.imprint_curve(&[top], &between).expect("joined");
    assert_eq!(cube.faces[top].inner_loops.len(), 1);
    // The fourth side closes it round a face of its own.
    let last = line([0.75, 0.75], [0.25, 0.75]);
    let made = cube.imprint_curve(&[top], &last).expect("closed");
    assert!(made.expect("an edge").new_face.is_some());
    assert_eq!(cube.faces[top].inner_loops.len(), 1);
    assert!(cube.validate_all().is_empty());
}

#[test]
fn along_an_edge_nothing_is_made_and_off_the_faces_it_declines() {
    let (mut cube, top) = cube();
    let along = cube.imprint_curve(&[top], &line([0.0, 0.0], [1.0, 0.0]));
    assert_eq!(along, Ok(None));
    let off = cube.imprint_curve(&[top], &line([2.0, 0.0], [2.0, 1.0]));
    assert!(matches!(off, Err(EulerError::OffTheFaces { .. })));
    assert_eq!(cube.vertices.len(), 8);
}
