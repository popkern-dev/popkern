//! The table over N bodies makes a triple point one vertex (W4).

use super::{PairInterference, build_over, merge_shared_operand_vertices};
use crate::tolerance_zone::candidates::Incidence;
use popkern_core::geometry::{Point3, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn block() -> BRep {
    let rect = |z: f64| {
        vec![
            Point3::new(-3.0, -3.0, z),
            Point3::new(3.0, -3.0, z),
            Point3::new(3.0, 3.0, z),
            Point3::new(-3.0, 3.0, z),
        ]
    };
    BRep::polygon_frustum(&rect(-2.0), &rect(0.0), Tolerance::default()).expect("block")
}

fn rod(x: f64) -> BRep {
    BRep::cylinder(1.0, 2.0, Tolerance::default())
        .and_then(|r| r.transform(&Transform3::translation(x, 0.0, -1.0)))
        .expect("rod")
}

/// A block and two rods standing through its top, their circles on the
/// top crossing at (0.5, ±√3/2, 0), where the rods' walls meet too:
/// three records of three pairs pass through each point inside their
/// spans, so no pair alone has a candidate there. The table over the
/// three bodies meets the records of different pairs on the faces they
/// share and holds each point as one group with records of every pair.
/// Negative control: meetings keyed by body pair, not by body (records
/// of different pairs never meet) leave the points without a vertex.
#[test]
fn a_triple_point_is_one_vertex_of_three_pairs() {
    let tol = Tolerance::default();
    let bodies = [block(), rod(0.0), rod(1.0)];
    let refs: Vec<&BRep> = bodies.iter().collect();
    let mut found = Vec::new();
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let ix = crate::intersect::find_intersections(refs[i], refs[j], &tol)
            .unwrap_or_else(|_| panic!("pair ({i}, {j}) intersects"));
        let hits = crate::tolerance_zone::candidates::interfering_hits(
            (refs[i], refs[j]),
            &ix,
            &ix.records,
            tol.linear(),
        );
        found.push(([i, j], ix, hits));
    }
    let interferences: Vec<PairInterference<'_>> = found
        .iter()
        .map(|(bodies, ix, hits)| PairInterference {
            bodies: *bodies,
            hits,
            contacts: &ix.contacts,
            records: &ix.records,
        })
        .collect();
    let over = build_over(&refs, &interferences, tol.linear());
    let res = over.table.resolution.as_ref().expect("the table resolves");
    for y in [0.75_f64.sqrt(), -0.75_f64.sqrt()] {
        let at = Point3::new(0.5, y, 0.0);
        let group = res
            .groups
            .iter()
            .position(|g| over.table.cands[g.anchor].position.distance_to(&at) < 1e-5);
        let Some(g) = group else {
            panic!("no vertex at the triple point {at:?}");
        };
        let mut pairs: Vec<[usize; 2]> = over
            .table
            .cands
            .iter()
            .enumerate()
            .filter(|&(k, _)| res.group_of[k] == g)
            .flat_map(|(_, c)| c.incidence.iter())
            .filter_map(|inc| match inc {
                Incidence::Record { record, .. } => {
                    let p = over.first.iter().rposition(|&f| f <= *record)?;
                    Some(interferences[p].bodies)
                }
                _ => None,
            })
            .collect();
        pairs.sort();
        pairs.dedup();
        assert_eq!(pairs, vec![[0, 1], [0, 2], [1, 2]], "at {at:?}");
    }
}

/// One operand vertex seen by two pairs is one candidate, but two
/// records leaving one point keep an end each, though their keys (the
/// pair's faces and the position) are equal. Failed with every equal
/// key merged (generated corpus CL-X3 8951 and four others: a record
/// left with no end, the table declined to the graph's identity).
#[test]
fn records_leaving_one_point_keep_their_ends() {
    use crate::tolerance_zone::tests::{cube, record_end, vertex};
    let body = cube();
    let Some(vh) = body.vertices.keys().next() else {
        panic!("the cube has vertices");
    };
    let at = Point3::new(0.0, 0.0, 0.0);
    let shared = |record: usize| {
        let mut c = record_end(record, 0.0, false, at);
        c.key = (c.key.0, 4, 7, 9, 11);
        c
    };
    let mut cands = vec![vertex(1, vh, at), shared(0), vertex(1, vh, at), shared(1)];
    merge_shared_operand_vertices(&mut cands);
    let ends: Vec<usize> = cands
        .iter()
        .filter_map(|c| match c.incidence.first() {
            Some(Incidence::Record { record, .. }) => Some(*record),
            _ => None,
        })
        .collect();
    assert_eq!(ends.len(), 2, "each record keeps its end: {ends:?}");
    assert_eq!(cands.len(), 3, "the vertex seen twice is one candidate");
}
