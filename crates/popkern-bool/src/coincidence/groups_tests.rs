use super::*;

/// Faces standing at `heights`, linked where they are within 1 of each
/// other; the cuts, as the pairs of heights they part.
fn cuts(heights: &[f64]) -> Vec<(i64, i64)> {
    let mut links = Vec::new();
    for i in 0..heights.len() {
        for j in i + 1..heights.len() {
            let gap = (heights[i] - heights[j]).abs();
            if gap <= 1.0 {
                let at = Point3::new(0.0, 0.0, 0.5 * (heights[i] + heights[j]));
                links.push(Link {
                    faces: (i, j),
                    gap,
                    at,
                });
            }
        }
    }
    let apart = |i: usize, j: usize| (heights[i] - heights[j]).abs() > 1.0;
    let mut out: Vec<(i64, i64)> = cut_links(&links, 1.0, apart)
        .into_iter()
        .map(|k| {
            let (i, j) = links[k].faces;
            let tenths = |h: f64| (h * 10.0).round() as i64;
            let (a, b) = (tenths(heights[i]), tenths(heights[j]));
            (a.min(b), a.max(b))
        })
        .collect();
    out.sort_unstable();
    out
}

#[test]
fn three_in_a_row_have_the_middle_one_for_leader() {
    assert!(cuts(&[0.0, 0.8, 1.6]).is_empty());
}

#[test]
fn a_longer_row_is_cut_the_same_way_in_every_order() {
    let row = [0.0, 0.8, 1.6, 2.4, 3.2];
    let first = cuts(&row);
    assert!(!first.is_empty());
    let mut order = row;
    // Every order of the five.
    fn each(k: usize, order: &mut [f64; 5], first: &[(i64, i64)]) {
        if k == order.len() {
            assert_eq!(cuts(order), first, "{order:?}");
            return;
        }
        for i in k..order.len() {
            order.swap(k, i);
            each(k + 1, order, first);
            order.swap(k, i);
        }
    }
    each(0, &mut order, &first);
}

#[test]
fn the_widest_link_goes_first() {
    // Nobody reaches both ends; with the widest cut, 1.4 reaches the rest.
    assert_eq!(cuts(&[0.0, 0.9, 1.4, 2.0]), vec![(0, 9)]);
}

#[test]
fn faces_side_by_side_stand_apart_from_nobody() {
    // Two faces of one body on one plane, a face of the other across both.
    let at = Point3::new(0.0, 0.0, 0.0);
    let link = |x, y| Link {
        faces: (x, y),
        gap: 0.0,
        at,
    };
    assert!(cut_links(&[link(0, 2), link(1, 2)], 1.0, |_, _| false).is_empty());
}
