//! PK-276 interactive-control variants of the sweep-family entry
//! points: cooperative cancellation with the structural "< 1 s clean
//! termination" detach layer, plus per-stage progress.
//!
//! Contract (shared with `popkern-shell::interactive`): with a cancel
//! token the pipeline runs detached on a worker thread over private
//! clones; the worker polls the same token at every stage boundary
//! (bounding post-cancel burn to one stage) and its progress events
//! reach the caller's reporter through the event sink. Without a
//! token it runs inline. A call with a never-fired token and a null
//! reporter produces the same result as the plain entry point.

use popkern_core::cancellation::{
    CancellationToken, DetachOutcome, EventSink, run_detach_on_cancel_with_events,
};
use popkern_core::geometry::{NurbsCurve, Point3, Vec3};
use popkern_core::naming::OperationId;
use popkern_core::progress::{OperationControl, ProgressEvent, StageTracker};
use popkern_core::tolerance::Tolerance;

use crate::error::SweepError;
use crate::surface::sweep_refine::FramePolicy;
use crate::types::{
    HelixSpec, LoftOptions, LoftSection, PipeRadius, SweepOptions, SweepProfile, SweepResult,
};

/// Run a sweep-family pipeline under an [`OperationControl`]: inline
/// when no token is present, detached (with sink-forwarded progress)
/// when one is.
fn run_controlled<F, M, W>(
    control: OperationControl<'_>,
    total_stages: usize,
    inline: F,
    make_worker: M,
) -> Result<SweepResult, SweepError>
where
    F: FnOnce(&mut StageTracker<'_, '_>) -> Result<SweepResult, SweepError>,
    M: FnOnce(CancellationToken) -> W,
    W: FnOnce(EventSink<ProgressEvent>) -> Result<SweepResult, SweepError> + Send + 'static,
{
    let OperationControl {
        cancel,
        mut reporter,
    } = control;
    match cancel {
        None => inline(&mut StageTracker::new(None, reporter, total_stages)),
        Some(token) => {
            let worker = make_worker(token.clone());
            match run_detach_on_cancel_with_events(token, worker, |event| {
                if let Some(r) = reporter.as_mut() {
                    r.on_stage(event);
                }
            }) {
                DetachOutcome::Completed(result) => result,
                DetachOutcome::Detached => Err(SweepError::Cancelled),
            }
        }
    }
}

/// [`crate::sweep`] with PK-276 interactive control.
pub fn sweep_with_control(
    profile: &SweepProfile,
    path: &NurbsCurve,
    options: &SweepOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        controlled_sweep(
            profile,
            path,
            options,
            tolerance,
            named_by,
            control,
            FramePolicy::Refined,
        )
    })
}

/// [`sweep_with_control`] under a frame policy.
fn controlled_sweep(
    profile: &SweepProfile,
    path: &NurbsCurve,
    options: &SweepOptions,
    tolerance: Tolerance,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
    policy: FramePolicy,
) -> Result<SweepResult, SweepError> {
    run_controlled(
        control,
        crate::pipeline::SWEEP_STAGE_COUNT,
        |tracker| {
            crate::pipeline::sweep_impl(
                profile, path, options, tolerance, named_by, tracker, policy,
            )
        },
        |token| {
            let (profile, path, options) = (profile.clone(), path.clone(), options.clone());
            move |mut sink: EventSink<ProgressEvent>| {
                let mut tracker = StageTracker::new(
                    Some(&token),
                    Some(&mut sink),
                    crate::pipeline::SWEEP_STAGE_COUNT,
                );
                crate::pipeline::sweep_impl(
                    &profile,
                    &path,
                    &options,
                    tolerance,
                    named_by,
                    &mut tracker,
                    policy,
                )
            }
        },
    )
}

/// [`crate::loft`] with PK-276 interactive control.
pub fn loft_with_control(
    sections: &[LoftSection],
    options: &LoftOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        guided_loft_with_control(sections, &[], options, named_by, control)
    })
}

/// [`crate::guided_loft`] with PK-276 interactive control (empty
/// `guides` = plain loft; the guide stage's event is then never
/// emitted).
pub fn guided_loft_with_control(
    sections: &[LoftSection],
    guides: &[NurbsCurve],
    options: &LoftOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        run_controlled(
            control,
            crate::pipeline::LOFT_STAGE_COUNT,
            |tracker| {
                crate::pipeline::loft_impl(sections, guides, options, tolerance, named_by, tracker)
            },
            |token| {
                let (sections, guides, options) =
                    (sections.to_vec(), guides.to_vec(), options.clone());
                move |mut sink: EventSink<ProgressEvent>| {
                    let mut tracker = StageTracker::new(
                        Some(&token),
                        Some(&mut sink),
                        crate::pipeline::LOFT_STAGE_COUNT,
                    );
                    crate::pipeline::loft_impl(
                        &sections,
                        &guides,
                        &options,
                        tolerance,
                        named_by,
                        &mut tracker,
                    )
                }
            },
        )
    })
}

/// [`crate::pipe`] with PK-276 interactive control.
pub fn pipe_with_control(
    path: &NurbsCurve,
    radius: &PipeRadius,
    options: &SweepOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        run_controlled(
            control,
            crate::pipeline::PIPE_STAGE_COUNT,
            |tracker| {
                crate::pipeline::pipe_impl(path, radius, options, tolerance, named_by, tracker)
            },
            |token| {
                let (path, radius, options) = (path.clone(), radius.clone(), options.clone());
                move |mut sink: EventSink<ProgressEvent>| {
                    let mut tracker = StageTracker::new(
                        Some(&token),
                        Some(&mut sink),
                        crate::pipeline::PIPE_STAGE_COUNT,
                    );
                    crate::pipeline::pipe_impl(
                        &path,
                        &radius,
                        &options,
                        tolerance,
                        named_by,
                        &mut tracker,
                    )
                }
            },
        )
    })
}

/// [`crate::helical_sweep`] with PK-276 interactive control. The
/// (cheap, analytic) helix path builds on the calling thread; the
/// sweep itself runs under the same contract as
/// [`sweep_with_control`].
pub fn helical_sweep_with_control(
    profile: &SweepProfile,
    spec: &HelixSpec,
    options: &SweepOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        let (path, mut warnings) = crate::helix::build_helix_path(spec)?;
        let mut result = controlled_sweep(
            profile,
            &path,
            options,
            tolerance,
            named_by,
            control,
            FramePolicy::Budgeted,
        )?;
        result.warnings.append(&mut warnings);
        Ok(result)
    })
}

/// [`crate::guided_sweep`] with PK-276 interactive control.
pub fn guided_sweep_with_control(
    profile: &SweepProfile,
    path: &NurbsCurve,
    guides: &[NurbsCurve],
    options: &SweepOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        run_controlled(
            control,
            crate::pipeline::GUIDED_SWEEP_STAGE_COUNT,
            |tracker| {
                crate::pipeline::guided_sweep_impl(
                    profile, path, guides, options, tolerance, named_by, tracker,
                )
            },
            |token| {
                let (profile, path, guides, options) = (
                    profile.clone(),
                    path.clone(),
                    guides.to_vec(),
                    options.clone(),
                );
                move |mut sink: EventSink<ProgressEvent>| {
                    let mut tracker = StageTracker::new(
                        Some(&token),
                        Some(&mut sink),
                        crate::pipeline::GUIDED_SWEEP_STAGE_COUNT,
                    );
                    crate::pipeline::guided_sweep_impl(
                        &profile,
                        &path,
                        &guides,
                        &options,
                        tolerance,
                        named_by,
                        &mut tracker,
                    )
                }
            },
        )
    })
}

/// [`crate::swept_blend`] with PK-276 interactive control.
pub fn swept_blend_with_control(
    profiles: &[(f64, SweepProfile)],
    path: &NurbsCurve,
    options: &SweepOptions,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        run_controlled(
            control,
            crate::pipeline::SWEPT_BLEND_STAGE_COUNT,
            |tracker| {
                crate::pipeline::swept_blend_impl(
                    profiles, path, options, tolerance, named_by, tracker,
                )
            },
            |token| {
                let (profiles, path, options) = (profiles.to_vec(), path.clone(), options.clone());
                move |mut sink: EventSink<ProgressEvent>| {
                    let mut tracker = StageTracker::new(
                        Some(&token),
                        Some(&mut sink),
                        crate::pipeline::SWEPT_BLEND_STAGE_COUNT,
                    );
                    crate::pipeline::swept_blend_impl(
                        &profiles,
                        &path,
                        &options,
                        tolerance,
                        named_by,
                        &mut tracker,
                    )
                }
            },
        )
    })
}

/// [`crate::revolve`] with PK-276 interactive control.
pub fn revolve_with_control(
    profile: &SweepProfile,
    axis_origin: &Point3,
    axis_direction: &Vec3,
    angle: f64,
    named_by: Option<OperationId>,
    control: OperationControl<'_>,
) -> Result<SweepResult, SweepError> {
    popkern_core::kept_report!(made {
        let tolerance = popkern_core::tolerance::Tolerance::default();
        run_controlled(
            control,
            crate::revolve::REVOLVE_STAGE_COUNT,
            |tracker| {
                crate::revolve::revolve_impl(
                    profile,
                    axis_origin,
                    axis_direction,
                    angle,
                    tolerance,
                    named_by,
                    tracker,
                )
            },
            |token| {
                let (profile, axis_origin, axis_direction) =
                    (profile.clone(), *axis_origin, *axis_direction);
                move |mut sink: EventSink<ProgressEvent>| {
                    let mut tracker = StageTracker::new(
                        Some(&token),
                        Some(&mut sink),
                        crate::revolve::REVOLVE_STAGE_COUNT,
                    );
                    crate::revolve::revolve_impl(
                        &profile,
                        &axis_origin,
                        &axis_direction,
                        angle,
                        tolerance,
                        named_by,
                        &mut tracker,
                    )
                }
            },
        )
    })
}
