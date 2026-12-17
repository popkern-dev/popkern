//! Every kernel entry point keeps a check report on the bodies it
//! returns (FD2 S3, design `check-reports.md` §7.2).
//!
//! An entry point wraps its body in [`kept_report!`](crate::kept_report):
//! when it returns, each body in its result carries a current report that
//! covers the serving profile (one already kept and still current is
//! reused, so a nested call's check is not run again). A body the caller
//! then edits loses it (`check_report` reads the content digest).

use super::{CheckProfile, CheckRequest};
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

/// Each body in `result` with a current report covering the serving
/// profile: kept now, or reused when one is current.
pub fn keep_serving_report<T: CarriesBodies>(mut result: T) -> T {
    let request = CheckRequest::new(CheckProfile::Serving);
    result.for_each_body(&mut |body| {
        body.checked(&request);
    });
    result
}

/// The body of a kernel entry point, its result's bodies keeping their
/// check reports ([`keep_serving_report`]). `?` and `return` inside the
/// block return from the entry point as before.
#[macro_export]
macro_rules! kept_report {
    ($body:block) => {
        $crate::validation::report::keep_serving_report((move || $body)())
    };
}
