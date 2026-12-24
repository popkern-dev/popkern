//! Every kernel entry point keeps a check report on the bodies it
//! returns (FD2 S3, design `check-reports.md` §7.2).
//!
//! An entry point wraps its body in [`kept_report!`](crate::kept_report):
//! when it returns, each body in its result carries a current report that
//! covers the serving profile (one already kept and still current is
//! reused, so a nested call's check is not run again). A body the caller
//! then edits loses it (`check_report` reads the content digest).

use super::{CheckProfile, CheckRequest};
use crate::error::{CoreError, ValidationError};
use crate::topology::BRep;

/// A value holding bodies an operation returns.
pub trait CarriesBodies {
    /// Visit each body.
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep));
}

impl CarriesBodies for BRep {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep)) {
        visit(self);
    }
}

impl<T: CarriesBodies> CarriesBodies for Vec<T> {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep)) {
        for item in self {
            item.for_each_body(visit);
        }
    }
}

impl<T: CarriesBodies> CarriesBodies for Option<T> {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep)) {
        if let Some(item) = self {
            item.for_each_body(visit);
        }
    }
}

impl<T: CarriesBodies, E> CarriesBodies for Result<T, E> {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep)) {
        if let Ok(item) = self {
            item.for_each_body(visit);
        }
    }
}

/// A body with what the operation reports beside it (diagnostics, maps,
/// warnings).
impl<T: CarriesBodies, X> CarriesBodies for (T, X) {
    fn for_each_body(&mut self, visit: &mut dyn FnMut(&mut BRep)) {
        self.0.for_each_body(visit);
    }
}

/// A result an entry point can return: one able to refuse a body past
/// the size box, as its own error (or no answer), so an entry point that
/// could not refuse does not compile.
pub trait HeldInSizeBox: CarriesBodies + Sized {
    /// The result, or its refusal when a body it holds reaches past the
    /// size box ([`BRep::outside_size_box`]).
    fn held_in_size_box(self) -> Self;
}

/// The first refusal among the bodies `result` holds.
fn refusal(result: &mut impl CarriesBodies) -> Option<ValidationError> {
    let mut found = None;
    result.for_each_body(&mut |body| {
        if found.is_none() {
            found = body.require_size_box().err();
        }
    });
    found
}

impl<T: CarriesBodies, E: From<CoreError>> HeldInSizeBox for Result<T, E> {
    fn held_in_size_box(mut self) -> Self {
        match refusal(&mut self) {
            Some(e) => Err(CoreError::Validation(e).into()),
            None => self,
        }
    }
}

impl<T: CarriesBodies> HeldInSizeBox for Option<T> {
    fn held_in_size_box(mut self) -> Self {
        match refusal(&mut self) {
            Some(_) => None,
            None => self,
        }
    }
}

/// Each body in `result` with a current report covering the serving
/// profile: kept now, or reused when one is current. A result holding a
/// body past the size box is refused instead.
///
/// In a build with checks on, a body with entities the entry point at
/// `site` says nothing of the origin of is recorded
/// (`CoreDecision::HistoryUnstated`).
pub fn keep_serving_report<T: HeldInSizeBox>(site: &'static str, result: T) -> T {
    let mut result = result.held_in_size_box();
    let request = CheckRequest::new(CheckProfile::Serving);
    result.for_each_body(&mut |body| {
        body.checked(&request);
        body.answer_somehow(site);
    });
    result
}

/// [`keep_serving_report`] of bodies a constructor made of nothing: every
/// entity of them is new.
pub fn keep_made_report<T: HeldInSizeBox>(site: &'static str, mut result: T) -> T {
    result.for_each_body(&mut BRep::state_new);
    keep_serving_report(site, result)
}

/// The body of a kernel entry point, its result's bodies keeping their
/// check reports and held to the size box ([`keep_serving_report`]). `?` and `return` inside the
/// block return from the entry point as before. A constructor, whose body
/// comes from nothing, says `kept_report!(made { .. })`.
#[macro_export]
macro_rules! kept_report {
    ($body:block) => {
        $crate::validation::report::keep_serving_report(
            concat!(module_path!(), ":", line!()),
            (move || $body)(),
        )
    };
    (made $body:block) => {
        $crate::validation::report::keep_made_report(
            concat!(module_path!(), ":", line!()),
            (move || $body)(),
        )
    };
}
