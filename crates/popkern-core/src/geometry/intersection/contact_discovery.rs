//! Finding where two surfaces are tangent (PK-1126).
//!
//! The intersector traces where surfaces cross; where they only touch
//! it emits nothing, by contract (the tangency-silent view callers rely
//! on). This module finds the touches, beside the curves.
//!
//! A contact is a critical point of the signed gap between the
//! surfaces, read over the first surface's parameters:
//!
//! `g(u, v) = (S₁(u, v) − S₂(c)) · n₂(c)`, `c` the closest point of `S₂`,
//!
//! where `g` is within the tolerance of zero. At an isolated touch `g`
//! has an extremum there, at a crossing of branches a saddle, along a
//! tangent curve a degenerate line of critical points; its Hessian at
//! the contact is the relative curvature the classifier reads
//! (`contact_classify`). Away from contacts, along the curves where the
//! surfaces cross, `g` passes through zero with a nonzero gradient and
//! is no critical point, so traced curves are not rediscovered.
//!
//! The search is a grid over the first surface's window, seeds where
//! the grid's gap gradient is locally least and the gap small, and a
//! damped Newton on `∇g = 0` from each, its derivatives by central
//! differences of `g`. A converged point is a contact when `|g| ≤ ε`
//! and the classifier accepts it (normals parallel); the classifier
//! then types it. A minimum of the gap above `ε` is a near miss, not a
//! contact, and is reported as one for observability.

use crate::geometry::Point3;
use crate::geometry::intersection::contact_classify::{
    ContactClassification, ContactScale, classify_contact,
};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// A window of a surface's parameters: `((u0, u1), (v0, v1))`.
pub type ParamWindow = ((f64, f64), (f64, f64));

/// Where two surfaces are tangent, and what they do there.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceContact {
    /// The contact point (on the first surface).
    pub point: Point3,
    /// Its parameters on the first surface.
    pub uv1: (f64, f64),
    /// Its parameters on the second surface.
    pub uv2: (f64, f64),
    /// The signed gap there (within the tolerance).
    pub gap: f64,
    /// What the surfaces do there.
    pub classification: ContactClassification,
}

/// A local minimum of the gap above the tolerance: the surfaces come
/// close without touching (reported, never acted on).
#[derive(Debug, Clone, PartialEq)]
pub struct NearMiss {
    /// The point on the first surface.
    pub point: Point3,
    /// The gap there.
    pub gap: f64,
}

/// Everything the search found.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ContactSearch {
    /// The contacts, in the first surface's parameter order.
    pub contacts: Vec<SurfaceContact>,
    /// Near misses within `NEAR_MISS_FACTOR` tolerances.
    pub near_misses: Vec<NearMiss>,
    /// Critical points of the signed gap past the near-miss band. Where
    /// the gap there has the opposite sign to the gap round it the
    /// surfaces overlap in a loop round it, which can be smaller than a
    /// curve search's grid (a ball sunk two thousandths into a dome met
    /// in no seed, SW-E 759).
    pub deep_extrema: Vec<NearMiss>,
}

/// Newton iterations per seed.
const NEWTON_STEPS: usize = 40;
/// Gaps up to this many tolerances are reported as near misses.
const NEAR_MISS_FACTOR: f64 = 100.0;

/// Find where `s1` over `w1` touches `s2` over `w2`: the same contacts
/// in either order. The search is seeded from both surfaces (a grid
/// over one surface's window can step over a contact the other's finds:
/// a plane's grid missed a paraboloid's tip resting on it, PK-1179),
/// each contact expressed on `s1` and classified in this order, one per
/// place.
pub fn find_surface_contacts(
    s1: &SurfaceGeometry,
    w1: ParamWindow,
    s2: &SurfaceGeometry,
    w2: ParamWindow,
    scale: ContactScale,
) -> ContactSearch {
    if planes::planes_meet_at_an_angle(s1, w1, s2, scale.linear) {
        return ContactSearch::default();
    }
    // Proved farther apart than any gap reported: each side's grid is a
    // closest point per station, and a boolean asks of every face pair
    // whose boxes meet (PK-1402).
    let clearance = NEAR_MISS_FACTOR * scale.linear;
    if crate::validation::windows_apart((s1, w1), (s2, w2), clearance) {
        return ContactSearch::default();
    }
    let mut out = one_sided(s1, w1, s2, w2, scale);
    let back = one_sided(s2, w2, s1, w1, scale);
    let near = 10.0 * scale.linear;
    for c in back.contacts {
        // Its foot on s1 is the contact there, read off the search's own
        // parameters (a closest point onto s2 fails at its pole).
        let (uv1, uv2) = (c.uv2, c.uv1);
        let point = s1.point_at(uv1.0, uv1.1);
        // Along s2's normal, or s1's where s2's chart has none (a
        // revolved cup's tip): parallel at a contact.
        let Some(n2) = s2
            .normal_at(uv2.0, uv2.1)
            .normalized()
            .or_else(|| s1.normal_at(uv1.0, uv1.1).normalized())
        else {
            continue;
        };
        let g0 = (point - s2.point_at(uv2.0, uv2.1)).dot(&n2);
        if g0.abs() > scale.linear {
            continue;
        }
        let gap = Gap { s2, w2 };
        let same = |o: &SurfaceContact| {
            o.point.distance_to(&point) <= near || one_zone(s1, &gap, o.uv1, uv1, scale.linear)
        };
        let Some(slot) = slot_for(&out.contacts, (g0, scale.linear), same) else {
            continue;
        };
        let Some((classification, uv1, uv2)) = placed(s1, w1, &gap, (uv1, uv2), scale) else {
            continue;
        };
        admit(
            &mut out.contacts,
            slot,
            SurfaceContact {
                point: s1.point_at(uv1.0, uv1.1),
                uv1,
                uv2,
                gap: g0,
                classification,
            },
        );
    }
    let lists = [
        (back.near_misses, &mut out.near_misses),
        (back.deep_extrema, &mut out.deep_extrema),
    ];
    for (found, list) in lists {
        for m in found {
            // On s1, at the foot of the point found on s2.
            let Some(point) = s1
                .closest_point(&m.point)
                .and_then(|c| into_window(s1, c, w1))
                .map(|c| s1.point_at(c.0, c.1))
            else {
                continue;
            };
            if !list.iter().any(|o| o.point.distance_to(&point) <= near) {
                list.push(NearMiss { point, gap: m.gap });
            }
        }
    }
    out.contacts.sort_by(|a, b| {
        a.uv1
            .0
            .total_cmp(&b.uv1.0)
            .then(a.uv1.1.total_cmp(&b.uv1.1))
    });
    out
}

/// [`find_surface_contacts`] seeded from `s1` alone.
fn one_sided(
    s1: &SurfaceGeometry,
    w1: ParamWindow,
    s2: &SurfaceGeometry,
    w2: ParamWindow,
    scale: ContactScale,
) -> ContactSearch {
    let gap = Gap { s2, w2 };
    let mut out = ContactSearch::default();
    // The poles first: a walk in the face chart beside one stops where
    // that chart lets it.
    let mut critical = singular::critical_about_singular_rows(s1, &gap, w1, scale);
    let window_step = grid::steps(w1).0.max(grid::steps(w1).1) * 1e-3;
    critical.extend(
        grid::seeds(s1, &gap, w1, scale)
            .into_iter()
            .filter_map(|seed| {
                newton_critical((s1, full_periods(s1, w1)), &gap, seed, window_step, w1)
            }),
    );
    for (uv1, g0) in critical {
        let point = s1.point_at(uv1.0, uv1.1);
        if g0.abs() > scale.linear {
            let list = if g0.abs() <= NEAR_MISS_FACTOR * scale.linear {
                &mut out.near_misses
            } else {
                &mut out.deep_extrema
            };
            if !list
                .iter()
                .any(|m| m.point.distance_to(&point) <= 10.0 * scale.linear)
            {
                list.push(NearMiss { point, gap: g0 });
            }
            continue;
        }
        let Some((_, uv2)) = gap.at(s1, uv1) else {
            continue;
        };
        let same = |c: &SurfaceContact| {
            c.point.distance_to(&point) <= 10.0 * scale.linear
                || one_zone(s1, &gap, c.uv1, uv1, scale.linear)
        };
        let Some(slot) = slot_for(&out.contacts, (g0, scale.linear), same) else {
            continue;
        };
        let Some((classification, uv1, uv2)) = placed(s1, w1, &gap, (uv1, uv2), scale) else {
            continue;
        };
        admit(
            &mut out.contacts,
            slot,
            SurfaceContact {
                point: s1.point_at(uv1.0, uv1.1),
                uv1,
                uv2,
                gap: g0,
                classification,
            },
        );
    }
    out.contacts.sort_by(|a, b| {
        a.uv1
            .0
            .total_cmp(&b.uv1.0)
            .then(a.uv1.1.total_cmp(&b.uv1.1))
    });
    out
}

/// The contact Newton reaches on the gap's gradient from `seed` on `s1`
/// (derivatives by central differences of `step`, parameter units, kept
/// inside `w1`), classified, when its gap is within `scale.linear`: a
/// known meeting place refined to the tangency it stands for (two
/// records of one face pair crossing meet only at a tangent crossing,
/// tangency design §4.8). `None` when Newton leaves the windows or the
/// gap there is past the tolerance.
pub fn contact_from(
    (s1, w1): (&SurfaceGeometry, ParamWindow),
    (s2, w2): (&SurfaceGeometry, ParamWindow),
    seed: (f64, f64),
    step: f64,
    scale: ContactScale,
) -> Option<SurfaceContact> {
    let gap = Gap { s2, w2 };
    let (uv1, g0) = singular::critical_beside_singular_row(s1, &gap, w1, seed, scale)
        .filter(|(_, g)| g.abs() <= scale.linear)
        .or_else(|| newton_critical((s1, full_periods(s1, w1)), &gap, seed, step, w1))?;
    if g0.abs() > scale.linear {
        return None;
    }
    let (_, uv2) = gap.at(s1, uv1)?;
    let (classification, uv1, uv2) = placed(s1, w1, &gap, (uv1, uv2), scale)?;
    Some(SurfaceContact {
        point: s1.point_at(uv1.0, uv1.1),
        uv1,
        uv2,
        gap: g0,
        classification,
    })
}

/// A contact read where it stands: what it is, and its parameters on each
/// surface.
type Placed = (ContactClassification, (f64, f64), (f64, f64));

/// What the surfaces make of a critical point of their gap, and where the
/// contact stands: on a pole of either chart it can't be told apart from,
/// else where it was found. Every contact is placed here, so a trace that
/// runs into one ends where the search says it is. (The search left one
/// 2e-7 from a ball's pole, where the four arms ended, and a union the two
/// did not part was refused for a pinch there: corpus ST-V 8874.)
fn placed(
    s1: &SurfaceGeometry,
    w1: ParamWindow,
    gap: &Gap<'_>,
    (uv1, uv2): ((f64, f64), (f64, f64)),
    scale: ContactScale,
) -> Option<Placed> {
    let (s2, w2) = (gap.s2, gap.w2);
    let back = Gap { s2: s1, w2: w1 };
    let row = singular::indistinct_row(s1, gap, w1, uv1, scale).or_else(|| {
        let (on2, on1) = singular::indistinct_row(s2, &back, w2, uv2, scale)?;
        Some((on1, on2))
    });
    // The pole stands for the contact where the two are parallel there too;
    // where they are not, a hair off it, the contact stands where it is (a
    // ball resting on a rod 1e-7 from its pole was no contact, and the march
    // followed a curve across it: corpus BL-E 7364).
    let read = |(uv1, uv2): ((f64, f64), (f64, f64))| {
        let found = classify_contact(s1, uv1, s2, uv2, scale).ok()?;
        Some((found, uv1, uv2))
    };
    row.and_then(read).or_else(|| read((uv1, uv2)))
}

/// Whether two contacts found at `a` and `b` on `s1` are one: the gap
/// stays within the tolerance all the way between them (the linear
/// tolerance is the resolution, PK-1131). A flat touch (a paraboloid's
/// tip in a ball of its curvature, the gap quartic) holds its gap
/// within the tolerance far past ten tolerances, and Newton from
/// several seeds stopped at points 2e-5 apart there, each kept as its
/// own touch. Between them along the chart, the shorter way round a
/// period.
fn one_zone(
    s1: &SurfaceGeometry,
    gap: &Gap<'_>,
    a: (f64, f64),
    b: (f64, f64),
    linear: f64,
) -> bool {
    let (pu, pv) = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(s1);
    let toward = |x: f64, y: f64, period: Option<f64>| {
        let d = y - x;
        match period.filter(|p| *p > 0.0) {
            Some(p) => d - p * (d / p).round(),
            None => d,
        }
    };
    let (du, dv) = (toward(a.0, b.0, pu), toward(a.1, b.1, pv));
    (1..ZONE_SAMPLES).all(|k| {
        let t = k as f64 / ZONE_SAMPLES as f64;
        gap.at(s1, (a.0 + t * du, a.1 + t * dv))
            .is_some_and(|(x, _)| x.abs() <= linear)
    })
}

/// Where a contact of gap `g0` goes among `found`: `None` when one it is
/// the same as (`same`) already stands at a gap as small, else
/// `Some(Some(i))` to replace the `i`th, `Some(None)` to add it. Within
/// one zone the touch is where the gap is extreme (a flat touch's tip,
/// not a point beside it where Newton stopped). Gaps a millionth of
/// `linear` apart are one gap read twice, and the first find stands: a
/// pole's exact touch gave way to one the face chart placed 1e-8 beside
/// it, for a gap of 1e-24 against 2e-16.
fn slot_for(
    found: &[SurfaceContact],
    (g0, linear): (f64, f64),
    same: impl Fn(&SurfaceContact) -> bool,
) -> Option<Option<usize>> {
    match found.iter().position(same) {
        Some(i) if found[i].gap.abs() <= g0.abs() + 1e-6 * linear => None,
        Some(i) => Some(Some(i)),
        None => Some(None),
    }
}

/// Puts `c` in the slot [`slot_for`] chose.
fn admit(found: &mut Vec<SurfaceContact>, slot: Option<usize>, c: SurfaceContact) {
    match slot {
        Some(i) => found[i] = c,
        None => found.push(c),
    }
}

/// Intervals of the segment [`one_zone`] samples.
const ZONE_SAMPLES: usize = 8;

/// The periods of `s`'s u and v the window spans whole, a closed clamped
/// chart's too: a step over its seam goes on at the other end.
fn full_periods(s: &SurfaceGeometry, w: ParamWindow) -> (Option<f64>, Option<f64>) {
    let (pu, pv) = crate::geometry::chart::ChartDescriptor::periods_of(s);
    let spans = |(lo, hi): (f64, f64), p: Option<f64>| {
        p.filter(|p| *p > 0.0 && (hi - lo).abs() >= p * (1.0 - 1e-9))
    };
    (spans(w.0, pu), spans(w.1, pv))
}

/// The signed gap of a point of `s1` from `s2` within its window.
struct Gap<'a> {
    s2: &'a SurfaceGeometry,
    w2: ParamWindow,
}

impl Gap<'_> {
    /// The gap at `uv` of `s1` and the closest parameters on `s2`;
    /// `None` when the closest point lies outside `s2`'s window.
    fn at(&self, s1: &dyn SurfaceEval, uv: (f64, f64)) -> Option<(f64, (f64, f64))> {
        let p = s1.point_at(uv.0, uv.1);
        self.reading(&p, self.s2.closest_point(&p)?)
    }

    /// The gap of `p` read at the foot `c` on `s2`; `None` outside its
    /// window.
    fn reading(&self, p: &Point3, c: (f64, f64)) -> Option<(f64, (f64, f64))> {
        let p = *p;
        let c = into_window(self.s2, c, self.w2)?;
        let q = self.s2.point_at(c.0, c.1);
        let n = evaluated_normal(self.s2, c).or_else(|| (p - q).normalized())?;
        Some(((p - q).dot(&n), c))
    }
}

/// The unit normal of `s` at `uv` in its evaluator's sense, exact at and
/// beside a chart's pole.
fn evaluated_normal(s: &SurfaceGeometry, uv: (f64, f64)) -> Option<crate::geometry::Vec3> {
    let evaluated = s.normal_at(uv.0, uv.1).normalized();
    let Some(n) = crate::geometry::chart::unit_normal(s, uv) else {
        return evaluated;
    };
    Some(match evaluated {
        Some(e) if e.dot(&n) < 0.0 => n * -1.0,
        _ => n,
    })
}

/// `uv` moved by whole periods into `w`, padded by a hundredth of its
/// extent; `None` if it lies outside.
fn into_window(s: &SurfaceGeometry, uv: (f64, f64), w: ParamWindow) -> Option<(f64, f64)> {
    let (pu, pv) = crate::geometry::chart::ChartDescriptor::evaluation_periods_of(s);
    let fit = |x: f64, (lo, hi): (f64, f64), period: Option<f64>| -> Option<f64> {
        let pad = 0.01 * (hi - lo).abs();
        let (lo, hi) = (lo.min(hi) - pad, lo.max(hi) + pad);
        let mut x = x;
        if let Some(p) = period.filter(|p| *p > 0.0) {
            while x < lo {
                x += p;
            }
            while x > hi {
                x -= p;
            }
        }
        (x >= lo && x <= hi).then_some(x)
    };
    Some((fit(uv.0, w.0, pu)?, fit(uv.1, w.1, pv)?))
}

#[path = "contact_discovery_newton.rs"]
mod newton;

#[path = "contact_discovery_grid.rs"]
mod grid;
#[path = "contact_discovery_held.rs"]
mod held;
#[path = "contact_discovery_planes.rs"]
mod planes;
#[path = "contact_discovery_singular.rs"]
mod singular;
use newton::newton_critical;
pub(crate) use planes::planes_meet_at_an_angle;

#[cfg(test)]
#[path = "contact_discovery_twin_tests.rs"]
mod twin_tests;

#[cfg(test)]
#[path = "contact_discovery_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "contact_discovery_singular_tests.rs"]
mod singular_tests;
