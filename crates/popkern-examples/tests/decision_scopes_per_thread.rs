//! An operation's decisions belong to whoever ran it, on its own thread
//! (`docs/architecture/decision-records.md` §1, §9).
//!
//! Before decision records, popkern-bool kept its sub-tolerance
//! features (and six other kinds of event) in lists shared by every
//! thread of the process and emptied by `take_*` functions, so a
//! server running two sessions at once could hand one session's
//! events to the other. Here thread A unites two blocks across a gap
//! under the linear tolerance (the slot is closed, a sub-tolerance
//! feature), then thread B unites two blocks a clear gap apart: A's
//! log must hold the closed slot and B's must not.

use popkern_bool::sub_tolerance::SubToleranceKind;
use popkern_bool::{BoolOperation, boolean};
use popkern_core::decision::{self, DecisionLog};
use popkern_core::geometry::{Point3, Transform3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

fn block(x0: f64, tol: Tolerance) -> BRep {
    let rect = |z: f64| {
        vec![
            Point3::new(x0, 0.0, z),
            Point3::new(x0 + 10.0, 0.0, z),
            Point3::new(x0 + 10.0, 10.0, z),
            Point3::new(x0, 10.0, z),
        ]
    };
    BRep::polygon_frustum(&rect(0.0), &rect(10.0), tol)
        .and_then(|b| b.transform(&Transform3::identity()))
        .expect("block")
}

/// The log of a union of two blocks `gap` apart, run on a thread of its own.
fn union_on_its_own_thread(gap: f64) -> DecisionLog {
    std::thread::spawn(move || {
        let tol = Tolerance::default();
        decision::record(|| {
            boolean(
                BoolOperation::Union,
                block(0.0, tol),
                block(10.0 + gap, tol),
                tol,
                None,
            )
            .expect("union")
        })
        .1
    })
    .join()
    .expect("thread")
}

#[test]
fn each_thread_receives_only_its_own_decisions() {
    // Half the resolution: a slot the union closes; a micron: apart.
    let half = 0.5 * popkern_core::resolution::LINEAR;
    let slot = union_on_its_own_thread(half);
    let apart = union_on_its_own_thread(1e-6);
    assert_eq!(
        slot.by_site("SubTolerance").count(),
        1,
        "the closed slot belongs to the thread that closed it: {:?}",
        slot.rendered()
    );
    let closed = popkern_bool::decision::BoolDecision::sub_tolerance(&slot);
    assert!(
        closed.iter().all(|f| f.kind == SubToleranceKind::SlotClosed
            && (f.measured_width - half).abs() < 1e-3 * half),
        "{closed:?}"
    );
    assert_eq!(
        apart.by_site("SubTolerance").count(),
        0,
        "the other thread made no sub-tolerance decision: {:?}",
        apart.rendered()
    );
}
