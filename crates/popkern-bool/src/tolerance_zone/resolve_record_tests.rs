use popkern_core::geometry::Point3;
use popkern_core::geometry::PortableMath;

use super::separation;

/// A closed polyline evaluator over `[0, 1]` through `pts`.
fn polyline(pts: Vec<Point3>) -> impl Fn(f64) -> Point3 + Copy {
    let pts: &'static [Point3] = Box::leak(pts.into_boxed_slice());
    move |t: f64| {
        let n = pts.len() - 1;
        let x = (t.clamp(0.0, 1.0) * n as f64).min(n as f64 - 1e-12);
        let k = x.floor() as usize;
        let f = x - k as f64;
        let (a, b) = (pts[k], pts[k + 1]);
        Point3::new(
            a.x + (b.x - a.x) * f,
            a.y + (b.y - a.y) * f,
            a.z + (b.z - a.z) * f,
        )
    }
}

/// A petal of the rose r = cos 8θ: it leaves (8e-8 beside) the origin and returns to it
/// through a crossing 22.5° wide, its end tangents near reversed (their
/// cosine −0.92). It closes there, the two ends one place: before the arm
/// test its reversed tangents read as a hairpin, the ends lay a whole
/// petal apart along it (recorded failing state: separation 2.05), and a
/// lobe of a figure eight at a tangent crossing became two vertices at
/// one point (scene 833).
#[test]
fn a_lobe_through_a_narrow_crossing_closes() {
    let n = 4000;
    let half = std::f64::consts::PI / 16.0;
    let petal = polyline(
        (0..=n)
            .map(|k| {
                // Starting 8e-8 off the origin: within the radii, not
                // exactly closed.
                let th = -half + 1e-8 + (2.0 * half - 1e-8) * k as f64 / n as f64;
                let r = (8.0 * th).pcos();
                Point3::new(r * th.pcos(), r * th.psin(), 0.0)
            })
            .collect(),
    );
    let d = separation(petal, (0.0, 1.0), (0.0, 1.0), 2e-6);
    assert!(d < 1e-6, "the petal's ends are one place: {d}");
}

/// A hairpin: out along a ray and back beside it within the radii, its
/// ends 1e-7 apart (within the radii, not exactly closed). Its ends stay
/// a whole hairpin apart along it.
#[test]
fn a_hairpin_keeps_its_ends_apart() {
    let n = 4000;
    let pin = polyline(
        (0..=n)
            .map(|k| {
                let t = k as f64 / n as f64;
                let a = std::f64::consts::PI * t;
                Point3::new(
                    a.psin(),
                    1e-7 * (2.0 * a).psin() + 5e-8 * (2.0 * t - 1.0),
                    0.0,
                )
            })
            .collect(),
    );
    let d = separation(pin, (0.0, 1.0), (0.0, 1.0), 2e-6);
    assert!(d > 1.9, "the hairpin's ends lie apart along it: {d}");
}
