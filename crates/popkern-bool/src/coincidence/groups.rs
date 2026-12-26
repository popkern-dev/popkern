//! Faces that are one place, in groups.
//!
//! Being close does not chain. Where A is within the reach of B and B of C,
//! A and C can be nearly two reaches apart, and a body that joins all three
//! joins faces that are not one place. A group therefore has a leader: a
//! face no other member stands apart from. While a set of linked faces has
//! none, its widest link is cut; that pair is two places, and is solved like
//! any other. What is cut depends on the gaps and on where the faces are,
//! never on the order the bodies came in.

use std::cmp::Ordering;

use popkern_core::geometry::Point3;

/// Two faces found to be one place, by their numbers in the caller's list.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Link {
    /// The two faces.
    pub(crate) faces: (usize, usize),
    /// The widest gap between them.
    pub(crate) gap: f64,
    /// The middle of the area both reach.
    pub(crate) at: Point3,
}

/// Gaps nearer each other than this part of the reach are the same length.
const ALIKE: f64 = 1e-3;

/// Which of `links` are cut so that every group has a leader. `apart` says
/// whether two faces stand apart where both are; `reach` is the distance
/// within which two places are one.
pub(crate) fn cut_links(
    links: &[Link],
    reach: f64,
    mut apart: impl FnMut(usize, usize) -> bool,
) -> Vec<usize> {
    let mut cut = Vec::new();
    let mut waiting = sets(links, &(0..links.len()).collect::<Vec<_>>());
    while let Some(set) = waiting.pop() {
        if has_leader(links, &set, &mut apart) {
            continue;
        }
        let Some(widest) = set
            .iter()
            .copied()
            .max_by(|&i, &j| wider(&links[i], &links[j], reach))
        else {
            continue;
        };
        cut.push(widest);
        let rest: Vec<usize> = set.into_iter().filter(|&i| i != widest).collect();
        waiting.extend(sets(links, &rest));
    }
    cut.sort_unstable();
    cut
}

/// Whether one face of the set stands apart from none of the others. Two
/// faces always have one, each being linked to the other.
fn has_leader(links: &[Link], set: &[usize], apart: &mut impl FnMut(usize, usize) -> bool) -> bool {
    if set.len() < 2 {
        return true;
    }
    let mut faces: Vec<usize> = set
        .iter()
        .flat_map(|&i| [links[i].faces.0, links[i].faces.1])
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let linked = |x: usize, y: usize| {
        set.iter()
            .any(|&i| links[i].faces == (x, y) || links[i].faces == (y, x))
    };
    // The most linked first: a leader is found at once in an ordinary group.
    let degree = |x: usize| {
        set.iter()
            .filter(|&&i| links[i].faces.0 == x || links[i].faces.1 == x)
            .count()
    };
    let mut order = faces.clone();
    order.sort_by_key(|&x| (std::cmp::Reverse(degree(x)), x));
    order.iter().any(|&x| {
        faces
            .iter()
            .all(|&y| x == y || linked(x, y) || !apart(x, y))
    })
}

/// The sets of `which` links joined through their faces.
fn sets(links: &[Link], which: &[usize]) -> Vec<Vec<usize>> {
    let mut sets: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    for &i in which {
        let (x, y) = links[i].faces;
        let (touching, rest): (Vec<_>, Vec<_>) = sets
            .into_iter()
            .partition(|(_, faces)| faces.contains(&x) || faces.contains(&y));
        sets = rest;
        let mut joined = (vec![i], vec![x, y]);
        for (links, faces) in touching {
            joined.0.extend(links);
            joined.1.extend(faces);
        }
        sets.push(joined);
    }
    sets.into_iter().map(|(links, _)| links).collect()
}

/// The wider link; of two alike, the one whose place comes later.
fn wider(x: &Link, y: &Link, reach: f64) -> Ordering {
    if (x.gap - y.gap).abs() > ALIKE * reach {
        return x.gap.total_cmp(&y.gap);
    }
    let place = |p: &Point3| [p.x, p.y, p.z];
    place(&x.at)
        .iter()
        .zip(place(&y.at))
        .map(|(a, b)| a.total_cmp(&b))
        .find(|c| c.is_ne())
        .unwrap_or(Ordering::Equal)
}

#[cfg(test)]
#[path = "groups_tests.rs"]
mod tests;
