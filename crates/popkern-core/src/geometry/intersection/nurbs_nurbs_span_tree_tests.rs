use super::*;

/// The control polygons of a helix's spans, four points each, at
/// height `pitch · (t − rise)`; every seventh span empty (no box, meets
/// nothing).
fn helix_spans(n: usize, rise: f64, pitch: f64) -> Vec<Vec<Point3>> {
    (0..n)
        .map(|k| {
            if k % 7 == 6 {
                return Vec::new();
            }
            (0..4)
                .map(|j| {
                    let t = (k as f64 + j as f64 / 3.0) * 0.21;
                    Point3::new(t.cos(), t.sin(), pitch * (t - rise))
                })
                .collect()
        })
        .collect()
}

/// Every pair tested, as the intersector did before the tree.
fn pairwise(a: &[Vec<Point3>], b: &[Vec<Point3>]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for (i, p) in a.iter().enumerate() {
        for (k, q) in b.iter().enumerate() {
            if let (Some(x), Some(y)) = (control_box(p), control_box(q))
                && boxes_overlap(&x, &y)
            {
                out.push((i, k));
            }
        }
    }
    out
}

fn through_tree(a: &[Vec<Point3>], b: &[Vec<Point3>]) -> Vec<(usize, usize)> {
    let tree = SpanTree::new(b.iter().map(|q| control_box(q)).collect());
    let mut out = Vec::new();
    for (i, p) in a.iter().enumerate() {
        if let Some(x) = control_box(p) {
            tree.for_each_overlap(&x, |k| out.push((i, k)));
        }
    }
    out
}

#[test]
fn tree_reports_the_pairwise_overlaps_in_order() {
    for (n1, n2) in [(1, 1), (3, 5), (17, 4), (40, 129), (90, 300)] {
        let a = helix_spans(n1, 0.0, 0.02);
        let b = helix_spans(n2, 0.0, -0.015);
        let want = pairwise(&a, &b);
        // Both start on (1, 0, 0): their first spans meet.
        assert!(want.contains(&(0, 0)), "{n1} x {n2}");
        assert_eq!(through_tree(&a, &b), want, "{n1} x {n2}");
    }
}

/// A circle met by a helix crossing its plane part way along: the
/// overlapping spans lie deep in the tree, past runs that miss.
#[test]
fn tree_finds_overlaps_part_way_along() {
    for rise in [5.0, 13.0, 30.0, 46.0] {
        let circle = helix_spans(32, 0.0, 0.0);
        let helix = helix_spans(300, rise, 0.01);
        let want = pairwise(&circle, &helix);
        assert!(want.iter().any(|&(_, k)| k > 16), "rise {rise}");
        assert_eq!(through_tree(&circle, &helix), want, "rise {rise}");
    }
}

/// Boxes touching at a face overlap (closed boxes, as before).
#[test]
fn touching_boxes_overlap() {
    let a = vec![vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)]];
    let b: Vec<Vec<Point3>> = (0..20)
        .map(|k| {
            let x = 1.0 + k as f64;
            vec![Point3::new(x, 0.5, 0.5), Point3::new(x + 1.0, 0.6, 0.6)]
        })
        .collect();
    assert_eq!(through_tree(&a, &b), vec![(0, 0)]);
}

#[test]
fn empty_trees_meet_nothing() {
    let a = helix_spans(5, 0.0, 0.0);
    assert!(through_tree(&a, &[]).is_empty());
    assert!(through_tree(&a, &[Vec::new(), Vec::new()]).is_empty());
}
