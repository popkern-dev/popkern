use super::*;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::nurbs_surface::NurbsSurface;

/// A half tube of radius 1 about a point off the axis, two rational quarter
/// arcs that run at their own speeds, one unit long.
fn half_tube() -> SurfaceGeometry {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let rim = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)];
    let column = |(x, y): (f64, f64)| [0.0, 1.0].map(|z| Point3::new(x + 3.0, y, z));
    SurfaceGeometry::Nurbs(NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.0, 0.3, 0.3, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: rim.into_iter().flat_map(column).collect(),
        num_u: 5,
        num_v: 2,
        weights: [1.0, w, 1.0, w, 1.0]
            .into_iter()
            .flat_map(|w| [w, w])
            .collect(),
    })
}

/// A rim read whole is its two sides of a knot read apart, wherever it
/// begins and ends. Recorded failing state: with the knot in the last
/// hundredth of a panel no point stood past it, and the reading missed the
/// jump there (corpus CR-V 16151, 4.6e-6 of a volume).
#[test]
fn a_rim_past_a_knot_is_the_sum_of_its_sides() {
    let tube = half_tube();
    let descriptor = ChartDescriptor::of(&tube, &Tolerance::default());
    let chart = Chart::new(&tube, &descriptor).expect("a chart");
    let rim = |a: f64, b: f64| {
        let pc = Pcurve::from(NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point3::new(a, 1.0, 0.0), Point3::new(b, 1.0, 0.0)],
            weights: vec![1.0; 2],
        });
        chart.trim(&pc, [1e-10; 2])
    };
    for k in 0..60 {
        let past = 0.7 * 0.8_f64.powi(k);
        let (whole, sides) = (
            rim(0.05, 0.3 + past),
            (rim(0.05, 0.3), rim(0.3, 0.3 + past)),
        );
        for (whole, (left, right)) in whole.into_iter().zip(sides.0.into_iter().zip(sides.1)) {
            let off = whole - left - right;
            assert!(off.abs() < 1e-9, "{past:e} past the knot: {off:e} off");
        }
    }
}
