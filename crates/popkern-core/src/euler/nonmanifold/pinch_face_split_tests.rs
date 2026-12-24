use crate::geometry::Point3;
use crate::topology::{BRep, VertexHandle};

/// A prism over a bow tie, its two lobes' shared corner made one vertex
/// on each cap: each cap's outer loop passes through it twice, both
/// runs winding as outer boundaries (two triangles meeting at a point).
fn bow_tie_prism() -> BRep {
    prism_pinched_at_one_one(|z| {
        vec![
            Point3::new(0.0, 0.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(2.0, 0.0, z),
            Point3::new(2.0, 2.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(0.0, 2.0, z),
        ]
    })
}

/// A prism over `ring` with its two corners at (1, 1) made one vertex on
/// each cap.
fn prism_pinched_at_one_one(ring: impl Fn(f64) -> Vec<Point3>) -> BRep {
    let mut b = BRep::polygon_frustum(&ring(0.0), &ring(1.0)).expect("bow-tie prism");
    for z in [0.0, 1.0] {
        let at = Point3::new(1.0, 1.0, z);
        let pair: Vec<VertexHandle> = b
            .vertices
            .iter()
            .filter(|(_, v)| v.position.distance_to(&at) < 1e-12)
            .map(|(h, _)| h)
            .collect();
        let [keep, gone] = pair[..] else {
            panic!("two corners at {at:?}: {pair:?}");
        };
        b.glue_vertices(keep, gone).expect("glues");
    }
    b
}

/// Recorded failing state: before the operator, each cap was one face
/// whose region is two triangles (one loop through the vertex twice),
/// counted as one disc. Each cap is parted into its two triangles.
#[test]
fn a_bow_tie_face_is_parted_into_its_two_pieces() {
    let mut b = bow_tie_prism();
    let faces = b.faces.len();
    let loops = b.loops.len();
    let given = b.clone();
    b.begin_history();
    assert_eq!(b.split_faces_at_pinches(), 2, "one split per cap");
    let history = b.history_of(&[&given]);
    assert!(history.unstated.is_empty() && history.deleted.is_empty());
    assert_eq!(b.faces.len(), faces + 2);
    assert_eq!(b.loops.len(), loops + 2);
    // No outer loop passes through a vertex twice any more.
    for (f, _) in b.faces.iter() {
        assert!(b.outer_loop_vertices_twice(f).is_empty());
    }
}

/// The everyday-body control: a cylinder's lateral loop passes its seam
/// vertex twice, and is one face (its runs do not close in the chart);
/// a box has no such loop. Neither changes.
#[test]
fn everyday_bodies_are_left_as_they_are() {
    for mut body in [
        BRep::cylinder(1.0, 2.0).expect("cylinder"),
        BRep::unit_cube().expect("cube"),
        BRep::sphere(1.0).expect("ball"),
    ] {
        let faces = body.faces.len();
        assert_eq!(body.split_faces_at_pinches(), 0);
        assert_eq!(body.faces.len(), faces);
    }
}

/// A lobe no wider than the tolerance bounds no area at the resolution
/// (PK-1131): the bow tie with its left lobe a sliver 0.075 resolutions
/// wide (its corners a unit apart, one a tenth of a resolution off the
/// line through the others) is
/// left one face. Failing state: before the width test its winding
/// sign parted the sliver as a piece (tier scene 1842, a tube's face).
#[test]
fn a_lobe_thinner_than_the_tolerance_is_not_a_piece() {
    let d = 0.1 * crate::tolerance::Tolerance::default().linear();
    let mut b = prism_pinched_at_one_one(|z| {
        vec![
            Point3::new(0.0, 1.0 - d, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(2.0, 0.0, z),
            Point3::new(2.0, 2.0, z),
            Point3::new(1.0, 1.0, z),
            Point3::new(-1.0, 1.0 + d, z),
        ]
    });
    let faces = b.faces.len();
    assert_eq!(b.split_faces_at_pinches(), 0);
    assert_eq!(b.faces.len(), faces);
}
