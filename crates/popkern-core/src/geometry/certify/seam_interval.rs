//! One s-interval's certified bounds (PK-499): the per-branch
//! Taylor-form enclosures of every seam quantity, united, with the
//! true midpoint value as the certified witness. See [`super::seam`].

use super::CertifyDecline;
use super::interval_vec::IntervalVec3;
use super::seam::InconclusiveReason;
use super::seam_projection::{ProjectedSide, ProjectionFailure};
use super::seam_state::{SeamQuantities, SeamSideSource, Series, seam_quantities};
use popkern_math::interval::Interval;

/// Side b under one of the two correspondence modes.
pub(super) enum SideB<'x> {
    /// Compared at equal seam fractions.
    Fraction(&'x mut SeamSideSource),
    /// Compared at certified foot points.
    Projected(&'x mut ProjectedSide),
    /// Compared at the fixed phase-shifted fraction
    /// `σ = phase + dir·s (mod 1)` of a closed side b.
    Shifted {
        /// Side b.
        side: &'x mut ProjectedSide,
        /// `σ(0)`.
        phase: f64,
        /// `dσ/ds`, ±1.
        dir: f64,
    },
}

/// Most smooth branch pairs one interval is enclosed through before
/// falling back to the hulled natural enclosure.
const MAX_BRANCH_PAIRS: usize = 16;

/// The width of the part a span stands for where it is met only at its
/// knot, in seam fractions: the rounding of the knot's place.
const KNOT_WIDTH: f64 = 16.0 * f64::EPSILON;

/// Bounds of one interval for (gap, sine, curvature): upper bounds
/// over the interval, and certified lower witnesses at its midpoint,
/// `None` where no point of side b was certified to correspond to it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct IntervalBounds {
    pub(super) upper: [f64; 3],
    pub(super) lower: Option<[f64; 3]>,
    pub(super) jacobian: [f64; 2],
}

pub(super) fn interval_bounds(
    a: &mut SeamSideSource,
    b: &mut SideB<'_>,
    lo: f64,
    hi: f64,
) -> Result<IntervalBounds, InconclusiveReason> {
    let m = 0.5 * lo + 0.5 * hi;
    let (whole, point) = (Interval::spanning(lo, hi), Interval::point(m));
    let side = |k: usize| move |e: CertifyDecline| InconclusiveReason::Side(k, e);
    // The true midpoint state (hulled at a knot) supplies the witness
    // and the hemisphere of side b's normal.
    let (a_m, _) = a.state(point).map_err(side(0))?;
    // Each piece: (midpoint quantities, interval quantities, the way
    // from the midpoint over the interval). Without a way only the
    // natural enclosure is sound.
    let mut pieces: Vec<(SeamQuantities, SeamQuantities, Option<Interval>)> = Vec::new();
    let middle = |part: Interval| Interval::point(part.mid());
    // Over a part as short as its rounding (a span met only at its knot)
    // the state is the middle's too.
    let at_once = |part: Interval| part.width() <= KNOT_WIDTH;
    // Certified true values at the midpoint: the witness is the least
    // of them (none certified: the interval measures no point).
    let witness_quantities: Vec<SeamQuantities> = match b {
        SideB::Fraction(src) => {
            let (b_m, _) = src.state(point).map_err(side(1))?;
            let flip = seam_quantities(&a_m, &b_m, false).normal_dot.mid() < 0.0;
            let branches_a = a.state_pieces(whole).map_err(side(0))?;
            let branches_b = src.state_pieces(whole).map_err(side(1))?;
            if branches_a.len() * branches_b.len() > MAX_BRANCH_PAIRS {
                let (a_t, _) = a.state(whole).map_err(side(0))?;
                let (b_t, _) = src.state(whole).map_err(side(1))?;
                let q_m = seam_quantities(&a_m, &b_m, flip);
                pieces.push((q_m, seam_quantities(&a_t, &b_t, flip), None));
            } else {
                for (key_a, part_a, a_t) in &branches_a {
                    for (key_b, part_b, b_t) in &branches_b {
                        let Some(part) = part_a.intersect(*part_b) else {
                            continue;
                        };
                        let m = middle(part);
                        let a_t = if part == *part_a {
                            *a_t
                        } else {
                            a.state_in(part, *key_a).map_err(side(0))?
                        };
                        let b_t = if part == *part_b {
                            *b_t
                        } else {
                            src.state_in(part, *key_b).map_err(side(1))?
                        };
                        let (a_mk, b_mk) = if at_once(part) {
                            (a_t, b_t)
                        } else {
                            (
                                a.state_in(m, *key_a).map_err(side(0))?,
                                src.state_in(m, *key_b).map_err(side(1))?,
                            )
                        };
                        pieces.push((
                            seam_quantities(&a_mk, &b_mk, flip),
                            seam_quantities(&a_t, &b_t, flip),
                            Some(part - m),
                        ));
                    }
                }
            }
            vec![seam_quantities(&a_m, &b_m, flip)]
        }
        SideB::Projected(_) | SideB::Shifted { .. } => {
            let failure = |f: ProjectionFailure| match f {
                ProjectionFailure::Side(e) => InconclusiveReason::Side(1, e),
                ProjectionFailure::NotContracting => InconclusiveReason::Correspondence,
            };
            let branches_a = a.state_pieces(whole).map_err(side(0))?;
            let mut witnesses = Vec::new();
            let mut flip = None;
            for (key_a, part, a_t) in &branches_a {
                let m = middle(*part);
                let a_mk = if at_once(*part) {
                    *a_t
                } else {
                    a.state_in(m, *key_a).map_err(side(0))?
                };
                let states = match &mut *b {
                    SideB::Shifted { side, phase, dir } => side
                        .shifted_states(*part, m.mid(), *phase, *dir)
                        .map_err(failure)?,
                    SideB::Projected(projected) => projected
                        .states_along(a_t, *part, &a_mk, m.mid())
                        .map_err(failure)?,
                    SideB::Fraction(_) => return Err(InconclusiveReason::Correspondence),
                };
                for (b_t, b_m) in &states.pieces {
                    let flip = *flip.get_or_insert_with(|| {
                        seam_quantities(&a_mk, b_m, false).normal_dot.mid() < 0.0
                    });
                    pieces.push((
                        seam_quantities(&a_mk, b_m, flip),
                        seam_quantities(a_t, b_t, flip),
                        Some(*part - m),
                    ));
                }
                let (a_true, _) = a.state(m).map_err(side(0))?;
                for truth in &states.witnesses {
                    let flip = flip.unwrap_or(false);
                    witnesses.push(seam_quantities(&a_true, truth, flip));
                }
            }
            witnesses
        }
    };
    let mut jacobian = [f64::INFINITY; 2];
    for (_, q_t, _) in &pieces {
        for (held, side) in jacobian.iter_mut().zip(q_t.jacobian) {
            *held = held.min(side.lo());
        }
    }
    // NaN-safe: a Jacobian bound that is not positive (or undefined)
    // is a degenerate chart.
    if jacobian
        .iter()
        .any(|j| j.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater))
    {
        return Err(InconclusiveReason::Jacobian);
    }
    let enclose = |at_m: Series, over: Series, way: Option<Interval>| -> Interval {
        way.map_or(over.c[0], |way| at_m.enclose_over(&over, way))
    };
    let max = |v: [f64; 3]| v.iter().copied().fold(0.0_f64, f64::max);
    // Upper bound: the worst branch piece; witness: the true midpoint.
    let bound = |pick: fn(&SeamQuantities) -> [Series; 3], euclidean: bool| {
        let mut upper = 0.0_f64;
        for (q_m, q_t, way) in &pieces {
            let (at_m, over) = (pick(q_m), pick(q_t));
            let parts: [Interval; 3] = std::array::from_fn(|k| enclose(at_m[k], over[k], *way));
            upper = upper.max(if euclidean {
                IntervalVec3::from_array(parts).norm_upper()
            } else {
                max(parts.map(Interval::mag))
            });
        }
        let lower = witness_quantities
            .iter()
            .map(|q| {
                let at_m = pick(q);
                let witness: [Interval; 3] = std::array::from_fn(|k| at_m[k].c[0]);
                if euclidean {
                    IntervalVec3::from_array(witness).norm_lower()
                } else {
                    max(witness.map(Interval::mig))
                }
            })
            .fold(f64::INFINITY, f64::min);
        (upper, lower)
    };
    let (gap, sine, curvature) = (
        bound(|q| q.gap, true),
        bound(|q| q.normal_cross, true),
        bound(|q| q.curvature, false),
    );
    let upper = [gap.0, sine.0, curvature.0];
    if upper.iter().any(|u| !u.is_finite()) {
        return Err(InconclusiveReason::Resolution);
    }
    Ok(IntervalBounds {
        upper,
        lower: (!witness_quantities.is_empty()).then_some([gap.1, sine.1, curvature.1]),
        jacobian,
    })
}
