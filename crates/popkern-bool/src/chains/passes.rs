//! Where a curve passes a point: every place it comes nearest to it, not
//! only the nearest one, since a curve that crosses itself passes one place
//! twice.

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_math::PortableMath as _;

/// Stations each span between two knots is read at.
const PER_SPAN: usize = 8;
/// Halvings of a bracket: down to the last bit of the parameter.
const HALVINGS: usize = 60;

/// The most a step may turn, in radians, to hold one nearest place: over a
/// step of length `l` turning by `a` the distance to a point `d` off has one
/// least value while `d a < l`, and no point farther than about three steps
/// is asked for.
const STRAIGHT: f64 = 0.3;
/// Times a step may be halved to turn no more than that.
const SPLITS: u32 = 16;

/// A curve read at stations, for many points.
pub(super) struct Run<'a> {
    curve: &'a NurbsCurve,
    /// Each station's parameter and point.
    stations: Vec<(f64, Point3)>,
}

impl<'a> Run<'a> {
    pub fn new(curve: &'a NurbsCurve) -> Self {
        let (t0, t1) = curve.parameter_range();
        let mut knots: Vec<f64> = std::iter::once(t0)
            .chain(curve.knots.iter().copied().filter(|&k| k > t0 && k < t1))
            .chain(std::iter::once(t1))
            .collect();
        knots.dedup();
        let mut stations = Vec::with_capacity(PER_SPAN * knots.len());
        for span in knots.windows(2) {
            for k in 0..PER_SPAN {
                let t = span[0] + (span[1] - span[0]) * k as f64 / PER_SPAN as f64;
                stations.push((t, curve.point_at(t)));
            }
        }
        stations.push((t1, curve.point_at(t1)));
        Self { curve, stations }
    }

    /// The parameters it is read at.
    pub fn parameters(&self) -> impl Iterator<Item = f64> + '_ {
        self.stations.iter().map(|&(t, _)| t)
    }

    /// The parameters at which the curve comes nearest `p`, within `within`
    /// of it. An open curve's end counts when the curve arrives there still
    /// closing in on `p`.
    pub fn passes(&self, p: &Point3, within: f64) -> Vec<f64> {
        let mut at: Vec<f64> = Vec::new();
        let last = self.stations.len().saturating_sub(2);
        for (i, w) in self.stations.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            self.nearest_places(p, within, (a, b), SPLITS, &mut at);
            // Negative while the curve closes in on `p`.
            if i == 0 && self.parting(a.0, p) > 0.0 {
                at.push(a.0);
            }
            if i == last && self.parting(b.0, p) < 0.0 {
                at.push(b.0);
            }
        }
        at.sort_by(f64::total_cmp);
        at.retain(|&t| self.curve.point_at(t).distance_to(p) <= within);
        at.dedup();
        at
    }

    /// Whether the curve at `t` closes in on `p`, under zero, or draws away.
    fn parting(&self, t: f64, p: &Point3) -> f64 {
        let away = self.curve.point_at(t) - *p;
        self.curve.derivative_at(t, 1).dot(&away)
    }

    /// Adds where the step from `a` to `b` comes nearest `p`, halving it
    /// while it bends: round the tip of a thin ellipse one step came up to a
    /// place, passed it and drew near its other side, closing in at both its
    /// ends, and the curve was not cut there (corpus YG-V 12109).
    fn nearest_places(
        &self,
        p: &Point3,
        within: f64,
        (a, b): ((f64, Point3), (f64, Point3)),
        splits: u32,
        at: &mut Vec<f64>,
    ) {
        let middle = 0.5 * (a.0 + b.0);
        let m = (middle, self.curve.point_at(middle));
        let length = a.1.distance_to(&m.1) + m.1.distance_to(&b.1);
        if a.1.distance_to(p).min(b.1.distance_to(p)) > within + 2.0 * length {
            return;
        }
        if splits > 0 && self.turn(a.0, middle) + self.turn(middle, b.0) > STRAIGHT {
            self.nearest_places(p, within, (a, m), splits - 1, at);
            self.nearest_places(p, within, (m, b), splits - 1, at);
            return;
        }
        if self.parting(a.0, p) > 0.0 || self.parting(b.0, p) < 0.0 {
            return;
        }
        let (mut lo, mut hi) = (a.0, b.0);
        for _ in 0..HALVINGS {
            let mid = 0.5 * (lo + hi);
            if self.parting(mid, p) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        at.push(hi);
    }

    /// The angle between the curve's ways at two parameters; none where it
    /// has no way.
    fn turn(&self, a: f64, b: f64) -> f64 {
        let way = |t: f64| self.curve.derivative_at(t, 1).normalized();
        match (way(a), way(b)) {
            (Some(x), Some(y)) => x.cross(&y).length().patan2(x.dot(&y)),
            _ => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve(points: &[[f64; 2]], knots: Vec<f64>, degree: usize) -> NurbsCurve {
        NurbsCurve {
            degree,
            knots,
            control_points: points
                .iter()
                .map(|p| Point3::new(p[0], p[1], 0.0))
                .collect(),
            weights: vec![1.0; points.len()],
        }
    }

    /// A loop crossing itself passes its crossing twice, and an end once.
    #[test]
    fn a_curve_crossing_itself_passes_the_place_twice() {
        let points = [[0.0, 0.0], [3.0, 2.0], [-2.0, 2.0], [1.0, 0.0]];
        let c = curve(&points, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3);
        let run = Run::new(&c);
        // By symmetry the curve crosses itself on x = 1/2.
        let (mut lo, mut hi) = (0.0, 0.5);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if c.point_at(mid).x < 0.5 {
                lo = mid
            } else {
                hi = mid
            }
        }
        let crossing = c.point_at(lo);
        let at = run.passes(&crossing, 1e-9);
        assert_eq!(at.len(), 2, "{at:?}");
        assert!((at[0] + at[1] - 1.0).abs() < 1e-9);
        let end = run.passes(&Point3::new(0.0, 0.0, 0.0), 1e-9);
        assert!(end.len() == 1 && end[0] < 1e-12, "{end:?}");
        assert!(run.passes(&Point3::new(0.5, -1.0, 0.0), 1e-3).is_empty());
    }

    /// Every place of a thin tip is passed there, where one step goes round
    /// it from one side to the other. The end weights put the tip at 0.45,
    /// nearer the station after it: the step ends farther out than places it
    /// passed on the way, and draws near them again.
    #[test]
    fn a_thin_tip_passes_each_of_its_places() {
        let points = [[0.0, 0.05], [20.0, 0.0], [0.0, -0.05]];
        let mut c = curve(&points, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
        let k = 0.55 / 0.45;
        c.weights = vec![1.0, k, k * k];
        let run = Run::new(&c);
        for step in 1..400 {
            let t = f64::from(step) / 400.0;
            let at = run.passes(&c.point_at(t), 1e-8);
            assert!(at.iter().any(|x| (x - t).abs() < 1e-6), "{t}: {at:?}");
        }
    }
}
