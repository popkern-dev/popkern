//! Curves already bounded against their two surfaces.
//!
//! One boolean solves a pair of surfaces once, but a partition, its folds,
//! the same operands under another operation and a feature tree played again
//! solve it anew and reach the same curves; proving them again was a fifth of
//! a partition's time. What [`bound_curve`] answers depends on the curve, its
//! two pcurves, the surfaces and the bound asked for, and on nothing else, so
//! both answers are remembered, by a digest of exactly those (every value's
//! bits). Per thread, and cleared when it outgrows its bound, as the check of
//! edges on their surfaces is (`validation::curve_surface_memo`).

use std::cell::{Cell, RefCell};

use popkern_math::hash::FastHashMap as HashMap;

use super::curve_bound::{CurveBoundDecline, bound_curve};
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::surface::SurfaceGeometry;
use crate::validation::report::content_hasher::ContentHasher;

/// Entries kept before the memo is cleared.
const CAPACITY: usize = 100_000;

type Bound = Result<f64, CurveBoundDecline>;

thread_local! {
    static BOUNDS: RefCell<HashMap<[u64; 2], Bound>> = RefCell::new(HashMap::default());
    static ANSWERED: Cell<u64> = const { Cell::new(0) };
}

/// [`bound_curve`], answered from this thread's memory where it was asked
/// before.
pub(crate) fn bound_curve_once(
    curve: &CurveOnSurface,
    surfaces: (&SurfaceGeometry, &SurfaceGeometry),
    within: f64,
) -> Bound {
    let mut digest = ContentHasher::new();
    digest.value(&(&curve.curve_3d, &curve.curve_uv1, &curve.curve_uv2));
    digest.value(&(surfaces.0, surfaces.1, within));
    let key = digest.finish();
    if let Some(known) = BOUNDS.with(|m| m.borrow().get(&key).cloned()) {
        ANSWERED.with(|n| n.set(n.get() + 1));
        return known;
    }
    let bound = bound_curve(curve, surfaces, within);
    BOUNDS.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() >= CAPACITY {
            m.clear();
        }
        m.insert(key, bound.clone());
    });
    bound
}

/// How many bounds this thread answered from memory.
#[cfg(test)]
pub(crate) fn answered() -> u64 {
    ANSWERED.with(Cell::get)
}
