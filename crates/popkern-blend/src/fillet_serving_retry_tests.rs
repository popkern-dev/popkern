use super::*;
use crate::progress::{FilletPhase, ProgressEvent, ProgressReporter};
use crate::types::FilletRadius;
use popkern_core::naming::OperationId;

/// Radii at a cube corner whose direct apex creases across its own seams:
/// the first pass serves it badly and the second is kept.
const CREASING: [f64; 3] = [0.15, 0.1, 0.1];

/// Fillets on every edge at the highest vertex of `body`.
fn at_the_top(body: &BRep, radii: [f64; 3]) -> Vec<FilletSpec> {
    let top = body
        .vertices
        .iter()
        .max_by(|a, b| {
            let height = |v: &popkern_core::topology::Vertex| {
                v.position.x + v.position.y + 3.0 * v.position.z
            };
            height(a.1).total_cmp(&height(b.1))
        })
        .map(|(vertex, _)| vertex)
        .expect("a vertex");
    let edges = body.half_edges.values().filter(|he| he.origin == top);
    edges
        .zip(radii)
        .map(|(he, r)| FilletSpec {
            edge: he.edge,
            radius: FilletRadius::Constant(r),
        })
        .collect()
}

/// Fires its token when the pipeline validates its request a second time:
/// the second pass has begun.
struct CancelSecondPass {
    token: cancellation::CancellationToken,
    passes: usize,
}

impl ProgressReporter for CancelSecondPass {
    fn on_phase(&mut self, event: ProgressEvent) {
        if event.phase == FilletPhase::Validate {
            self.passes += 1;
            if self.passes == 2 {
                self.token.cancel();
            }
        }
    }
}

/// A cancel during the second pass is a cancel: not the first pass's
/// decline (a steep apex the body gate refuses), nor its badly served
/// body (a cube corner that creases).
#[test]
fn a_cancel_during_the_second_pass_is_a_cancel() {
    let steep = BRep::n_gonal_pyramid(3, 1.0, 3.0).expect("pyramid");
    let cube = BRep::unit_cube().expect("cube");
    for (body, radii) in [(steep, [0.04, 0.06, 0.05]), (cube, CREASING)] {
        let token = cancellation::CancellationToken::new();
        let mut reporter = CancelSecondPass {
            token: token.clone(),
            passes: 0,
        };
        let stopped = fillet_edges_internal(
            &body,
            &at_the_top(&body, radii),
            &FilletOptions::default(),
            Tolerance::default(),
            None,
            Some(&token),
            Some(&mut reporter),
        );
        assert_eq!(reporter.passes, 2, "a second pass runs");
        assert!(
            matches!(stopped, Err(BlendError::Cancelled)),
            "{:?}",
            stopped.err()
        );
    }
}

/// The caller's context holds the names of the pass that served and none
/// of the other's: what the second pass alone writes.
#[test]
fn only_the_served_pass_names_the_result() {
    let cube = BRep::unit_cube().expect("cube");
    let specs = at_the_top(&cube, CREASING);
    let options = FilletOptions::default();
    let context = || TrackingContext::new(OperationId::default());

    let mut both = context();
    let result = fillet_edges_internal(
        &cube,
        &specs,
        &options,
        Tolerance::default(),
        Some(&mut both),
        None,
        None,
    )
    .expect("the corner serves");
    let retries = &result.repair_report.serving_self_intersection_retries;
    assert!(retries[0].detail.contains("-> retry"), "{retries:?}");

    let mut second = context();
    let excluded = retries.iter().map(|r| r.vertex).collect();
    fillet_edges_attempt(
        &cube,
        &specs,
        &options,
        Tolerance::default(),
        &mut Some(&mut second),
        None,
        &mut None,
        &excluded,
        &mut Vec::new(),
    )
    .expect("the second pass serves");
    assert_eq!(format!("{both:?}"), format!("{second:?}"));
}
