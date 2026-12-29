//! Where a point lies against a triangle.

use super::Point3;

/// A triangle by its corners.
pub type Tri = [Point3; 3];

/// The point of `tri` closest to `p`.
pub fn closest_on_triangle(p: &Point3, tri: &Tri) -> Point3 {
    let [a, b, c] = *tri;
    let ab = b - a;
    let ac = c - a;
    let ap = *p - a;
    let d1 = ab.dot(&ap);
    let d2 = ac.dot(&ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = *p - b;
    let d3 = ab.dot(&bp);
    let d4 = ac.dot(&bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return a + ab * v;
    }
    let cp = *p - c;
    let d5 = ab.dot(&cp);
    let d6 = ac.dot(&cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return a + ac * w;
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + (c - b) * w;
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    a + ab * v + ac * w
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Over the face, past an edge and past a corner.
    #[test]
    fn a_point_falls_on_the_face_an_edge_or_a_corner() {
        let at = Point3::new;
        let tri = [at(0.0, 0.0, 0.0), at(4.0, 0.0, 0.0), at(0.0, 4.0, 0.0)];
        for (p, foot) in [
            (at(1.0, 1.0, 3.0), at(1.0, 1.0, 0.0)),
            (at(2.0, -1.0, 1.0), at(2.0, 0.0, 0.0)),
            (at(-1.0, 2.0, 1.0), at(0.0, 2.0, 0.0)),
            (at(3.0, 3.0, 0.0), at(2.0, 2.0, 0.0)),
            (at(-1.0, -1.0, 0.0), at(0.0, 0.0, 0.0)),
            (at(6.0, -1.0, 0.0), at(4.0, 0.0, 0.0)),
            (at(-1.0, 6.0, 0.0), at(0.0, 4.0, 0.0)),
        ] {
            let found = closest_on_triangle(&p, &tri);
            assert!(found.distance_to(&foot) < 1e-12, "{p:?}: {found:?}");
        }
    }
}
