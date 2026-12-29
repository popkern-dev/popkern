//! Whether a cap row no ring crosses lies in the face, read by parity in
//! the band chart (chart-service.md §6a, step 2, until W2c moves the
//! point-in-face authority onto the chart service, PK-1273).

use popkern_core::geometry::Point3;
use popkern_core::geometry::chart::atlas::along_offset;
use popkern_core::geometry::chart::{Axis, ChartDescriptor};
use popkern_core::geometry::surface::{SurfaceEval, SurfaceGeometry};
use popkern_math::PortableMath;

use super::super::BoundaryRing;
use super::Cut;

/// `b` moved by whole periods along the row to the branch nearest `a`.
fn along_step(cut: &Cut, a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let Some(p) = cut.period else { return b };
    let d = along_offset(Some(p), cut.along(a), cut.along(b), 1.0);
    let d = if d > 0.5 * p { d - p } else { d };
    let along = cut.along(a) + d;
    match cut.cap.singular.axis {
        Axis::V => (along, b.1),
        Axis::U => (b.0, along),
    }
}

/// The chart step square to the segment `(du, dv)` at `uv`, on its left and
/// as long as it, both read in space. Read in the chart, a thousandth of a
/// segment beside a pole stepped over a face 3e-4 wide there, whose rest of
/// the ball was meshed in its place (corpus CS-V 16097).
fn left_step(surface: &SurfaceGeometry, uv: (f64, f64), (du, dv): (f64, f64)) -> (f64, f64) {
    let ratio = surface.partial_v(uv.0, uv.1).length() / surface.partial_u(uv.0, uv.1).length();
    if ratio.is_finite() && ratio > 0.0 {
        (-dv * ratio, du / ratio)
    } else {
        (-dv, du)
    }
}

/// The reference's step off its segment, as a share of the segment's length.
const ASIDE: f64 = 1e-3;
/// A segment met nearer than this share is the segment itself: a seam's other
/// side is the same line a period on.
const ITSELF: f64 = 1e-9;

/// The way off a ring's segment into the face.
struct Aside {
    /// The segment's middle, and the step square to it as long as it is.
    from: (f64, f64),
    way: (f64, f64),
    /// The ring, and the segment on it.
    segment: (usize, usize),
    /// The segment's length in space.
    length: f64,
}

impl Aside {
    /// How far along the way, in steps of it, another segment is first met. A
    /// thousandth of a segment 6 mm long went across a face 5 microns wide, two
    /// arcs either side of a ball's seam, and the rest of the ball was meshed
    /// in its place (corpus SB-V 16901).
    fn first_across(&self, cut: &Cut, rings: &[Unfolded]) -> f64 {
        let cross = |a: (f64, f64), b: (f64, f64)| a.0 * b.1 - a.1 * b.0;
        let (m, way) = (self.from, self.way);
        let mut first = f64::INFINITY;
        for (ring, (uv, _)) in rings.iter().enumerate() {
            for i in (0..uv.len()).filter(|&i| (ring, i) != self.segment) {
                let a = along_step(cut, m, uv[i]);
                let b = along_step(cut, a, uv[(i + 1) % uv.len()]);
                let (run, off) = ((b.0 - a.0, b.1 - a.1), (a.0 - m.0, a.1 - m.1));
                let area = cross(way, run);
                if area == 0.0 {
                    continue;
                }
                let (t, s) = (cross(off, run) / area, cross(off, way) / area);
                if t > ITSELF && (0.0..=1.0).contains(&s) {
                    first = first.min(t);
                }
            }
        }
        first
    }
}

/// Whether `cut`'s row lies in the face, by parity in the band chart (see
/// the call site): a reference point a hair to the face side of a ring
/// sample lying in the band (the face lies left of its loops when the
/// flag is set), the vertical segment from it to the row at its own
/// along coordinate, and the rings' crossings of that segment. With no
/// ring in the band (a small face, or the rest of a ball round one, whose
/// loop lies wholly inside the cap) the reference is the cap's: answering
/// `false` there dropped the cap's row while the far cap's, whose band
/// holds the loop, was kept (generated corpus PB-I 2026, PK-1400).
pub(super) fn row_in_face_by_parity(
    cut: &Cut,
    surface: &SurfaceGeometry,
    (built, descriptor, reach): (&[BoundaryRing], &ChartDescriptor, f64),
    orientation: bool,
) -> bool {
    let unfolded: Vec<Unfolded> = built
        .iter()
        .map(|r| rows_unfolded(r, descriptor, reach))
        .collect();
    let coordinate_of =
        |uv: (f64, f64), p: &Point3| cut.coordinate(surface.closest_point(p).unwrap_or(uv));
    let in_band = |c: f64| (c - cut.cap.at) * cut.toward_band > cut.eps;
    // The reference: the ring segment longest in space in the band (a
    // well-conditioned left side), offset a thousandth of its length in
    // space; a segment beside a pole is long in the chart alone (a rim
    // passing 1e-5 from the pole turned 2 rad in 1e-5: offset by a
    // thousandth of that, the reference stepped over the next segment and
    // the far pole's row read as in the face); a
    // ring wholly inside the cap has none there, and its longest segment
    // in the cap serves (the path from it to the row runs away from the
    // pole, so parity reads the same).
    let reference = |admits: &dyn Fn(f64) -> bool| {
        let mut best: Option<Aside> = None;
        for (ring, (uv, pos)) in unfolded.iter().enumerate() {
            let n = uv.len();
            for i in 0..n {
                // The step on one branch: across the seam a raw step runs
                // back nearly a period (a dome's rim: it was the longest,
                // its left the wrong pole).
                let (a, b) = (uv[i], along_step(cut, uv[i], uv[(i + 1) % n]));
                let len = (b.0 - a.0).phypot(b.1 - a.1);
                let in_space = pos[i].distance_to(&pos[(i + 1) % n]);
                if len > 0.0
                    && in_space > 0.0
                    && best.as_ref().is_none_or(|b| in_space > b.length)
                    && admits(coordinate_of(a, &pos[i]))
                    && admits(coordinate_of(b, &pos[(i + 1) % n]))
                {
                    let m = (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
                    let (du, dv) = left_step(surface, m, (b.0 - a.0, b.1 - a.1));
                    let way = if orientation { (du, dv) } else { (-du, -dv) };
                    best = Some(Aside {
                        from: m,
                        way,
                        segment: (ring, i),
                        length: in_space,
                    });
                }
            }
        }
        best
    };
    // A segment along the pole row itself (an unfolded pole sample's) has
    // no length in space to be left of.
    let off_singular_row = |c: f64| {
        let span = cut.cap.at - cut.cap.singular.at;
        (c - cut.cap.singular.at) / span > 1e-9
    };
    let reference = reference(&in_band).or_else(|| reference(&off_singular_row));
    let Some(aside) = reference else {
        return false;
    };
    let step = ASIDE.min(aside.first_across(cut, &unfolded) / 2.0);
    let ((mu, mv), (du, dv)) = (aside.from, aside.way);
    let r = (mu + step * du, mv + step * dv);
    // The vertical segment from r to the row, in (along, coordinate).
    let (ra, rc) = (cut.along(r), cut.coordinate(r));
    let (lo, hi) = (rc.min(cut.cap.at), rc.max(cut.cap.at));
    let period = cut.period;
    let mut crossings = 0usize;
    for (uv, _) in &unfolded {
        let n = uv.len();
        // Each sample's along coordinate unwrapped once round the ring
        // (each step to the branch nearest the last): a sample two
        // segments share is one number, so the half-open test counts a
        // ray through it once. Unwrapped per segment, its two copies
        // differed by a rounding and the ray through it counted both (a
        // dome's inner face read the lower row as in the face).
        let mut along = Vec::with_capacity(n + 1);
        if let Some(first) = uv.first() {
            along.push(cut.along(*first));
        }
        for i in 0..n {
            let (prev, next) = (along[i], cut.along(uv[(i + 1) % n]));
            along.push(match period {
                Some(p) => {
                    let d = popkern_core::geometry::chart::atlas::along_offset(
                        Some(p),
                        prev,
                        next,
                        1.0,
                    );
                    prev + if d > 0.5 * p { d - p } else { d }
                }
                None => next,
            });
        }
        for i in 0..n {
            let (ac, bc) = (cut.coordinate(uv[i]), cut.coordinate(uv[(i + 1) % n]));
            let (aa, ba) = (along[i], along[i + 1]);
            let shifts: Vec<f64> = match period {
                Some(p) => {
                    let k = ((ra - aa.min(ba)) / p).floor();
                    vec![k * p, (k - 1.0) * p, (k + 1.0) * p]
                }
                None => vec![0.0],
            };
            for s in shifts {
                let (x0, x1) = (aa + s, ba + s);
                // Half-open in along (a segment holds its low end, not its
                // high one): a ray through a ring sample counts it once.
                // Strict on both ends, a ray through a sample counted
                // neither segment (a sphere zone's top and bottom rims
                // share their azimuths, and the reference sat on one: the
                // lower row read as in the face, PK-1225).
                if (x0 <= ra) == (x1 <= ra) {
                    continue;
                }
                let t = (ra - x0) / (x1 - x0);
                let c = ac + (bc - ac) * t;
                if c > lo && c < hi {
                    crossings += 1;
                }
            }
        }
    }
    crossings.is_multiple_of(2)
}

/// A ring's chart samples and their places.
type Unfolded = (Vec<(f64, f64)>, Vec<Point3>);

/// A ring's samples (and their places) with each sample at a chart
/// singularity unfolded into its row: the row's points at the along
/// coordinates of the samples either side. A pole sample carries one
/// along coordinate, so the ring's two steps to it are chords across the
/// chart; the face runs along the row between them. A corner ball's
/// sliver at its pole (two meridians and a rim close to the row) read its
/// chord to the pole as its longest segment, the reference left of it
/// fell outside the sliver, and the far cap's row read as in the face
/// (generated corpus SL-X 688, PK-1308). Two edges meeting at the pole
/// leave a sample each there: one visit, unfolded once between the
/// samples either side of the run (one by one, the ring ran out and back
/// along the row and its longest step was that fold: CB-V 8310, PK-1400).
fn rows_unfolded(ring: &BoundaryRing, descriptor: &ChartDescriptor, reach: f64) -> Unfolded {
    let n = ring.uv.len();
    let rows: Vec<Option<(f64, bool)>> = ring
        .pos
        .iter()
        .map(|p| {
            (n >= 3)
                .then(|| {
                    popkern_core::geometry::chart::ops::singular_point_near(descriptor, p, reach)
                })
                .flatten()
                .map(|(row, collapses_u)| (row.at, collapses_u))
        })
        .collect();
    let mut uv = Vec::with_capacity(n + 2);
    let mut pos = Vec::with_capacity(n + 2);
    for i in 0..n {
        let before = (i + n - 1) % n;
        match rows[i] {
            // Inside a run: unfolded at its first sample.
            Some(_) if rows[before] == rows[i] => {}
            Some((at, collapses_u)) => {
                let after = (1..n)
                    .map(|k| (i + k) % n)
                    .find(|&j| rows[j] != rows[i])
                    .unwrap_or(before);
                let (prev, next) = (ring.uv[before], ring.uv[after]);
                let (a, b) = if collapses_u {
                    ((prev.0, at), (next.0, at))
                } else {
                    ((at, prev.1), (at, next.1))
                };
                uv.extend([a, b]);
                pos.extend([ring.pos[i], ring.pos[i]]);
            }
            None => {
                uv.push(ring.uv[i]);
                pos.push(ring.pos[i]);
            }
        }
    }
    (uv, pos)
}
