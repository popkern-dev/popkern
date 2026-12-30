//! Where a stretch of a curve lies on a face, read at points of it.

use popkern_core::geometry::Point3;
use popkern_core::topology::EdgeHandle;
use popkern_core::validation::FaceUvContainment;

use super::face_trim::{FaceTrim, TrimEdge};
use super::leeway::Leeway;
use super::touch_ends::TouchEnd;
use super::{ChainDeclined, Lying, Side};

/// The fractions of a stretch it is read at, the middle first.
const STATIONS: [f64; 7] = [0.5, 0.25, 0.75, 0.0625, 0.9375, 0.375, 0.625];
/// Halvings between two stations read on different sides: down to the last
/// bit of the parameter.
const HALVINGS: usize = 60;

/// What reading a stretch says.
pub(super) enum Read {
    /// It lies in one way from end to end.
    One(Lying),
    /// It stays within the reach of an edge that leaves the other surface:
    /// its ends are one place, this one.
    Touch {
        t: f64,
        point: Point3,
        edge: EdgeHandle,
    },
    /// It crosses the boundary here.
    Crosses { t: f64, point: Point3 },
}

/// A curve read on one face.
pub(super) struct Reader<'a> {
    /// The face read, its boundary, and which of the curve's two it is.
    pub side: Side<'a>,
    pub trim: &'a FaceTrim,
    pub on: usize,
    /// The touches it ends at.
    pub touches: &'a [TouchEnd],
    /// The curve and how far it may stand from where its surfaces meet.
    pub leeway: &'a Leeway<'a>,
}

impl Reader<'_> {
    pub fn read(&self, (from, to): (f64, f64)) -> Result<Read, ChainDeclined> {
        let mut clear: Option<(f64, bool)> = None;
        let mut beside = None;
        for f in STATIONS {
            let t = from + (to - from) * f;
            if self.touches.iter().any(|x| x.holds(&self.leeway.point(t))) {
                continue;
            }
            if let Some((edge, foot)) = self.beside(t) {
                beside = beside.or(Some((t, edge, foot)));
                continue;
            }
            let inside = self.holds(t)?;
            match clear {
                Some((s, was)) if was != inside => {
                    return self.crossing((s, was), t);
                }
                Some(_) => {}
                None => clear = Some((t, inside)),
            }
        }
        Ok(match (clear, beside) {
            (Some((_, true)), _) => Read::One(Lying::Inside),
            (Some((_, false)), _) | (None, None) => Read::One(Lying::Outside),
            (None, Some((_, edge, _))) if edge.on_other => Read::One(Lying::Along(edge.edge)),
            (None, Some((t, edge, point))) => Read::Touch {
                t,
                point,
                edge: edge.edge,
            },
        })
    }

    /// The edge the curve can't be told from at `t`, and its point there:
    /// nearer than either may stand from where the surfaces meet.
    fn beside(&self, t: f64) -> Option<(&TrimEdge, Point3)> {
        let p = self.leeway.point(t);
        let (edge, foot) = self
            .trim
            .nearest(&p, self.leeway.most(self.leeway.here(t)))?;
        let one = foot.distance_to(&p) <= self.leeway.reach
            || self
                .leeway
                .passes(t, &foot, self.leeway.edge(self.on, &foot));
        one.then_some((edge, foot))
    }

    fn holds(&self, t: f64) -> Result<bool, ChainDeclined> {
        let Side {
            brep,
            face,
            surface,
        } = self.side;
        let at = self.leeway.chart(self.on, t);
        match brep.face_uv_trim_containment_within(face, surface, at, f64::EPSILON) {
            Some(FaceUvContainment::Interior) => Ok(true),
            Some(FaceUvContainment::Outside | FaceUvContainment::Boundary) => {
                Ok(self.trim.on_seam(&self.leeway.point(t), self.leeway.reach))
            }
            None => Err(ChainDeclined::Unread {
                at: self.leeway.point(t),
            }),
        }
    }

    /// The crossing between `s`, read as `was`, and `t`, read otherwise.
    fn crossing(&self, (s, was): (f64, bool), t: f64) -> Result<Read, ChainDeclined> {
        let (mut same, mut other) = (s, t);
        for _ in 0..HALVINGS {
            let mid = 0.5 * (same + other);
            if self.holds(mid)? == was {
                same = mid;
            } else {
                other = mid;
            }
        }
        let p = self.leeway.point(other);
        let foot = self.trim.nearest(&p, f64::INFINITY);
        Ok(Read::Crosses {
            t: other,
            point: foot.map_or(p, |(_, foot)| foot),
        })
    }
}
