use std::cmp::Ordering;

use super::*;

/// Deterministic xorshift.
struct Rng(u64);

impl Rng {
    /// From -1 to 1.
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    }

    fn vector(&mut self, size: f64) -> [f64; 3] {
        [0; 3].map(|_| size * self.unit())
    }
}

#[test]
fn a_tie_is_a_tie() {
    let (origin, tie) = ([0.0; 3], Some(Ordering::Equal));
    let (far, along) = ([3.0, 4.0, 0.0], [0.0, 0.0, 1.0]);
    assert_eq!(distance_plainly(far, origin, 5.0), None);
    assert_eq!(distance_exactly(far, origin, 5.0), tie);
    // One step of the last place either way is not.
    let over = distance_exactly([3.0, 4.0_f64.next_up(), 0.0], origin, 5.0);
    assert_eq!(over, Some(Ordering::Greater));
    let under = distance_exactly(far, origin, 5.0_f64.next_up());
    assert_eq!(under, Some(Ordering::Less));
    // Square to one another, of any length.
    let (a, b) = ([1e-9, 0.0, 0.0], [0.0, 7.0, 0.0]);
    assert_eq!(sine_plainly(a, b, 1.0), None);
    assert_eq!(sine_exactly(a, b, 1.0), tie);
    for height in [0.5, -0.5] {
        let point = [9.0, 9.0, height];
        assert_eq!(plane_distance_plainly(point, origin, along, 0.5), None);
        assert_eq!(plane_distance_exactly(point, origin, along, 0.5), tie);
    }
    let triangle = [origin, [3.0, 0.0, 7.0], [3.0, 4.0, 7.0]].map(|p| [p[0], p[1], 7.0]);
    assert_eq!(polygon_area_plainly(&triangle, 6.0), None);
    assert_eq!(polygon_area_exactly(&triangle, 6.0), tie);
}

#[test]
fn plain_floats_tell_what_is_clear() {
    let told = distance_plainly([1.0, 2.0, 3.0], [1.0, 2.0, 3.0 + 1e-6], 1e-8);
    assert_eq!(told, Some(Ordering::Greater));
    let told = sine_plainly([1.0, 0.0, 0.0], [1.0, 1e-7, 0.0], 1e-6);
    assert_eq!(told, Some(Ordering::Less));
    // Directions as short as a chart's normals on a tiny face.
    let told = sine_plainly([1e-12, 0.0, 0.0], [0.0, 1e-12, 0.0], 1e-6);
    assert_eq!(told, Some(Ordering::Greater));
}

#[test]
fn no_reach_is_only_the_same_place() {
    let p = [1e-200, 0.0, 5.0];
    assert_eq!(distance_exactly(p, p, 0.0), Some(Ordering::Equal));
    let near = [0.0, 0.0, 5.0];
    assert_eq!(distance_exactly(p, near, 0.0), Some(Ordering::Greater));
    for told in [distance_plainly(p, p, -1.0), distance_exactly(p, p, -1.0)] {
        assert_ne!(told, Some(Ordering::Less));
    }
}

#[test]
fn what_no_number_tells_stays_untold() {
    let (p, up, zero) = ([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [0.0; 3]);
    for wild in [f64::NAN, f64::INFINITY] {
        let q = [wild, 0.0, 0.0];
        assert_eq!(distance_plainly(p, q, 1e-8).filter(|o| o.is_lt()), None);
        assert_eq!(distance_exactly(p, q, 1e-8), None);
        assert_eq!(distance_exactly(p, q, -1.0), None);
        assert_eq!(sine_exactly(p, q, 0.1), None);
        assert_eq!(plane_distance_exactly(p, p, q, 1e-8), None);
        assert_eq!(polygon_area_exactly(&[p, q, up], 1e-8), None);
    }
    // Both under the range of a square.
    let tiny = [1e-170, 0.0, 0.0];
    assert_eq!(distance_plainly(tiny, zero, 1e-170), None);
    assert_eq!(distance_exactly(tiny, zero, 1e-170), None);
    assert_eq!(sine_plainly(zero, up, 0.1), None);
    assert_eq!(sine_exactly(zero, up, 0.1), None);
}

/// How the three questions were answered before: the doubt taken from the
/// answer's own size, and two floats for the careful pass.
fn by_the_answers_size(value: f64, limit: f64, steps: f64) -> bool {
    let doubt = steps * f64::EPSILON * value.max(limit);
    value + doubt < limit || value <= limit + doubt && value < limit
}

/// Two the replaced bounds called under the limit, sure of it; both are
/// over.
#[test]
fn recorded_wrong_answers_are_right() {
    let a = [-0.58, -0.57, 0.96];
    let b = [
        -0.985_999_925_518_446_8,
        -0.969_000_042_138_966_3,
        1.632_000_092_295_597_7,
    ];
    let sine = 5.289_028_043_643_236_5e-8;
    assert_eq!(sine_plainly(a, b, sine), None);
    assert_eq!(sine_exactly(a, b, sine), Some(Ordering::Greater));

    let point = [
        -0.057_623_894_717_186_32,
        0.951_277_256_196_039_6,
        1.056_864_206_193_185,
    ];
    let origin = [
        0.250_198_545_049_676_65,
        0.451_277_256_196_039_64,
        0.825_997_363_868_037_8,
    ];
    let normal = [0.6, 0.0, 0.8];
    assert_eq!(plane_distance_plainly(point, origin, normal, 1e-8), None);
    let told = plane_distance_exactly(point, origin, normal, 1e-8);
    assert_eq!(told, Some(Ordering::Greater));
}

#[test]
fn near_the_limit_a_plain_answer_is_the_exact_one() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let (mut old_wrong, mut untold) = ([0; 2], [0; 4]);
    // Tells the exact answer, and holds the plain one to it.
    let mut held = |question: usize, plain: Option<Ordering>, exact: Option<Ordering>| {
        assert!(exact.is_some());
        match plain {
            Some(_) => assert_eq!(plain, exact, "question {question}"),
            None => untold[question] += 1,
        }
        exact == Some(Ordering::Less)
    };
    for _ in 0..20_000 {
        // Nearly parallel, the limit a few steps from their own sine.
        let a = rng.vector(1.0);
        let off = rng.vector(1e-7);
        let b = [0, 1, 2].map(|k| 1.7 * a[k] + off[k]);
        let cross = |i: usize, j: usize| a[i] * b[j] - a[j] * b[i];
        let cross = [cross(1, 2), cross(2, 0), cross(0, 1)];
        let sine = (dot(cross, cross) / (dot(a, a) * dot(b, b))).sqrt();
        let sine = sine * (1.0 + 1e-9 * rng.unit());
        let under = held(0, sine_plainly(a, b, sine), sine_exactly(a, b, sine));
        let limit = sine * sine * dot(a, a) * dot(b, b);
        let was = by_the_answers_size(dot(cross, cross), limit, 12.0);
        old_wrong[0] += usize::from(was != under);

        // A point a few steps from a tolerance off a plane, far from the
        // plane's own origin.
        let normal = [0.6, 0.0, 0.8];
        let origin = rng.vector(1.0);
        let along = rng.unit();
        let height = 1e-8 * (1.0 + 1e-7 * rng.unit());
        let point = [
            origin[0] + 0.8 * along + height * 0.6,
            origin[1] + rng.unit(),
            origin[2] - 0.6 * along + height * 0.8,
        ];
        let under = held(
            1,
            plane_distance_plainly(point, origin, normal, 1e-8),
            plane_distance_exactly(point, origin, normal, 1e-8),
        );
        let between = [0, 1, 2].map(|k| point[k] - origin[k]);
        let was = by_the_answers_size(dot(between, normal).abs(), 1e-8, 6.0);
        old_wrong[1] += usize::from(was != under);

        // Two points a step or two from a reach apart.
        let (p, q) = (rng.vector(1.0), rng.vector(1.0));
        let between = [0, 1, 2].map(|k| p[k] - q[k]);
        let reach = dot(between, between).sqrt() * (1.0 + 1e-15 * rng.unit());
        held(
            2,
            distance_plainly(p, q, reach),
            distance_exactly(p, q, reach),
        );

        // A sliver far from the origin, its area a few steps from the limit.
        let tip = rng.vector(1e-3);
        let far = rng.vector(1.0);
        let corners = [0.0, 1.0, 0.5].map(|t| [0, 1, 2].map(|k| far[k] + t * tip[k]));
        let mut corners = corners.to_vec();
        corners[2][0] += 1e-9;
        let legs = |n: usize| [0, 1, 2].map(|k| corners[n][k] - corners[0][k]);
        let (u, v) = (legs(1), legs(2));
        let cross = |i: usize, j: usize| u[i] * v[j] - u[j] * v[i];
        let cross = [cross(1, 2), cross(2, 0), cross(0, 1)];
        let area = 0.5 * dot(cross, cross).sqrt() * (1.0 + 1e-6 * rng.unit());
        held(
            3,
            polygon_area_plainly(&corners, area),
            polygon_area_exactly(&corners, area),
        );
    }
    // The control: the bounds this replaces answer hundreds of them wrong.
    assert!(old_wrong.iter().all(|n| *n > 50), "{old_wrong:?}");
    assert!(untold.iter().all(|n| *n > 1000), "{untold:?}");
}
