//! Each site's record renders the shadow line the site wrote before
//! decision records existed, text for text: the expected strings below
//! are the old `format!` calls, applied to the same values (a reason
//! once carried as text is spelled as its `Debug` of that text was).

use super::*;
use crate::error::ContactKind;
use crate::propagation_report::PropagationDeclineReason;
use crate::sub_tolerance::SubToleranceKind;
use popkern_core::decision::{DecisionDetail, DecisionKind};
use popkern_core::geometry::Point3;
use popkern_core::topology::FaceHandle;

fn error() -> BoolError {
    BoolError::ValidationFailed("open shell".into())
}

fn contact(x: f64) -> NonManifoldContact {
    NonManifoldContact {
        kind: ContactKind::Edge,
        location: Point3::new(x, 0.5, 0.25),
    }
}

/// (record, the line the site wrote before).
pub(super) fn cases() -> Vec<(BoolDecision, String)> {
    let e = error();
    let face = FaceHandle::default();
    let op = BoolOperation::Union;
    let at = contact(1.0);
    let face_contact = FaceContact {
        face_a: face,
        face_b: face,
        point: Point3::new(0.0, 1.0, 2.0),
        uv_a: (0.1, 0.2),
        uv_b: (0.3, 0.4),
        gap: 1.5e-7,
        side: None,
    };
    let tally = ProbeTally {
        probes: 9,
        inside: 0,
        outside: 9,
        on_boundary: 0,
    };
    let feature = SubToleranceFeature {
        kind: SubToleranceKind::SlotClosed,
        location: Point3::new(10.0, 5.0, 5.0),
        measured_width: 5e-7,
        tolerance: 1e-6,
    };
    let decline = ResolutionDecline::ToleranceGrowthExceeded {
        group: 1,
        candidate: 2,
        needed: 3e-6,
        cap: 2e-6,
    };
    let shadow_event = ComplexShadowEvent {
        operation: op,
        outcome: crate::complex_shadow::ComplexShadowOutcome::Agree,
        fragments: 12,
        classifications: 3,
        nonmanifold: (0, 0),
    };
    let counts = BodyCounts {
        vertices: 8,
        edges: 12,
        faces: 6,
        shells: 1,
    };
    vec![
        (
            BoolDecision::TouchingUnionAnswer {
                declined: e.clone(),
            },
            format!("TouchingUnionAnswer {e}"),
        ),
        (
            BoolDecision::PinchFaceSplit { faces: 2 },
            format!("PinchFaceSplit {}", 2),
        ),
        (
            BoolDecision::TangentPinchUnmet {
                unmet: vec![at.clone(), contact(2.0)],
            },
            format!("TangentPinchUnmet {} at {:?}", 2, at.location),
        ),
        (
            BoolDecision::ContactCurveUnmarked {
                error: EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default()),
            },
            format!(
                "ContactCurveUnmarked {}",
                EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default())
            ),
        ),
        (
            BoolDecision::TraceInSharedArea {
                faces: Default::default(),
                at: at.location,
            },
            format!(
                "TraceInSharedArea faces {:?} {:?} at {:?}",
                popkern_core::topology::FaceHandle::default(),
                popkern_core::topology::FaceHandle::default(),
                at.location
            ),
        ),
        (
            BoolDecision::CurveGaveOut {
                faces: Default::default(),
                why: popkern_core::geometry::curve_account::CurveStop::Orbits,
                at: at.location,
            },
            format!(
                "CurveGaveOut Orbits faces {:?} {:?} at {:?}",
                popkern_core::topology::FaceHandle::default(),
                popkern_core::topology::FaceHandle::default(),
                at.location
            ),
        ),
        (
            BoolDecision::MissedContact {
                search: MissedContactSearch::SelfContact,
                contacts: vec![at.clone()],
            },
            format!("MissedContact {} {} at {:?}", "self", 1, at.location),
        ),
        (
            BoolDecision::ContactSidesDecided {
                relation: Relation::Apart,
                forward: tally,
                reverse: Some(tally),
            },
            format!(
                "ContactSidesDecided {:?} probes {:?} {:?}",
                Relation::Apart,
                tally,
                Some(tally)
            ),
        ),
        (
            BoolDecision::ContactSidesContradicted {
                sides: Sides::Disagree,
                probed: Some(Relation::Apart),
            },
            format!(
                "ContactSidesContradicted {:?} probes {:?}",
                Sides::Disagree,
                Some(Relation::Apart)
            ),
        ),
        (
            BoolDecision::UndecidedContact {
                contact: face_contact.clone(),
                reason: popkern_core::geometry::intersection::contact_classify::ContactUndecidedReason::RingNotConverged,
            },
            format!(
                "UndecidedContact faces {:?} {:?} at {:?} gap {:.3e}: {}",
                face_contact.face_a,
                face_contact.face_b,
                face_contact.point,
                face_contact.gap,
                "a ring height did not converge"
            ),
        ),
        (
            BoolDecision::ImprintFallback {
                declined: e.clone(),
            },
            format!("ImprintFallback {e}"),
        ),
        (
            BoolDecision::PrimaryFallback {
                operation: op,
                declined: Some(e.clone()),
            },
            format!("PrimaryFallback {op:?} {e}"),
        ),
        (
            BoolDecision::PrimaryFallback {
                operation: op,
                declined: None,
            },
            format!("PrimaryFallback {op:?} {}", "no error"),
        ),
        (
            BoolDecision::VertexTableFallback {
                decline: Some(decline.clone()),
            },
            format!("VertexTableFallback {:?}", Some(&decline)),
        ),
        (
            BoolDecision::PartitionFallback {
                bodies: 3,
                expr: Some(SetExpr::Any),
                declined: e.clone(),
            },
            format!("PartitionFallback {} bodies {:?}: {e}", 3, SetExpr::Any),
        ),
        (
            BoolDecision::PartitionFallback {
                bodies: 3,
                expr: None,
                declined: e.clone(),
            },
            format!("PartitionFallback {} bodies (predicate): {e}", 3),
        ),
        (
            BoolDecision::SheetFlattened { deviation: 0.00125 },
            "SheetFlattened off_plane 1.250e-3".to_string(),
        ),
        (
            BoolDecision::PartitionFallbackSheet {
                kind: SheetOperationKind::SolidMinusSheet,
                declined: e.clone(),
            },
            format!(
                "PartitionFallback sheet {:?}: {e}",
                SheetOperationKind::SolidMinusSheet
            ),
        ),
        (
            BoolDecision::GlueAtTouchesFallback {
                glue: Some(EulerError::UnknownEdge(
                    popkern_core::topology::EdgeHandle::default(),
                )),
            },
            format!(
                "GlueAtTouchesFallback {:?}",
                Some(
                    EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default())
                        .to_string()
                )
            ),
        ),
        (
            BoolDecision::GlueAtTouchesFallback { glue: None },
            format!("GlueAtTouchesFallback {:?}", None::<String>),
        ),
        (
            BoolDecision::GeneralDeclined {
                cause: GeneralDeclineCause::GluedInvalid(
                    popkern_core::error::ValidationError::DanglingReference {
                        what: popkern_core::error::DanglingKind::EmptyShell {
                            shell: Default::default(),
                        },
                    },
                ),
            },
            format!(
                "GeneralDeclined: {}",
                format_args!(
                    "glued body invalid: {}",
                    popkern_core::error::ValidationError::DanglingReference {
                        what: popkern_core::error::DanglingKind::EmptyShell {
                            shell: Default::default(),
                        },
                    }
                )
            ),
        ),
        (
            BoolDecision::GeneralDeclined {
                cause: GeneralDeclineCause::GlueFailed(EulerError::UnknownEdge(
                    popkern_core::topology::EdgeHandle::default(),
                )),
            },
            format!(
                "GeneralDeclined: {}",
                EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default())
            ),
        ),
        (
            BoolDecision::CoincidentGlueDeclined {
                error: EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default()),
            },
            format!(
                "CoincidentGlueDeclined {}",
                EulerError::UnknownEdge(popkern_core::topology::EdgeHandle::default())
            ),
        ),
        (
            BoolDecision::IdentityRepair { repaired: 5 },
            format!("IdentityRepair {}", 5),
        ),
        (
            BoolDecision::PerturbationFallback {
                operation: op,
                declined: e.clone(),
            },
            format!("PerturbationFallback {op:?} {e}"),
        ),
        (
            BoolDecision::PerturbationServed {
                operation: op,
                offset: Vec3::new(1e-7, 0.0, 0.0),
            },
            format!(
                "PerturbationServed {op:?} offset {:?}",
                Vec3::new(1e-7, 0.0, 0.0)
            ),
        ),
        (
            BoolDecision::SubTolerance(feature),
            format!("SubTolerance {feature}"),
        ),
        (
            BoolDecision::ComplexShadow(shadow_event.clone()),
            format!("{shadow_event:?}"),
        ),
        (
            BoolDecision::ResolutionShadow(ResolutionShadow::default()),
            format!("{:?}", ResolutionShadow::default()),
        ),
        (
            BoolDecision::ShortcutOracle {
                shortcut: "touching",
                operation: op,
                verdict: OracleVerdict::Compared {
                    probes: 64,
                    mismatched: 0,
                    short: counts,
                    general: counts,
                },
            },
            format!(
                "ShortcutOracle {} {op:?} {}",
                "touching",
                format_args!(
                    "{} probes={} mismatched={} short={} general={}",
                    "agree", 64, 0, "V8E12F6S1", "V8E12F6S1"
                )
            ),
        ),
        (
            BoolDecision::ShortcutOracle {
                shortcut: "containment",
                operation: op,
                verdict: OracleVerdict::ShortDeclined {
                    general: counts,
                    error: e.clone(),
                },
            },
            format!(
                "ShortcutOracle {} {op:?} {}",
                "containment",
                format_args!("disagree short-declined general={} ({e})", "V8E12F6S1")
            ),
        ),
        (
            BoolDecision::HistoryDisagreement(HistoryDisagreement {
                operation: "boolean",
                entity: popkern_core::topology::FaceHandle::default().into(),
                operand: 1,
                source: popkern_core::topology::FaceHandle::default().into(),
                mismatch: Mismatch::NotSaid,
                at: Point3::new(0.0, 0.0, 0.0),
            }),
            format!(
                "HistoryDisagreement boolean {:?} not said a piece of {:?} of operand 1 at {:?}",
                popkern_core::precision::EntityHandle::from(
                    popkern_core::topology::FaceHandle::default()
                ),
                popkern_core::precision::EntityHandle::from(
                    popkern_core::topology::FaceHandle::default()
                ),
                Point3::new(0.0, 0.0, 0.0)
            ),
        ),
        (
            BoolDecision::SubsumedPass {
                pass: "closure_moved",
                count: 3,
                moved: 2.5e-7,
            },
            format!("SubsumedPass {} {} {:.3e}", "closure_moved", 3, 2.5e-7),
        ),
        (
            BoolDecision::ContactDiscovery {
                pairs: 4,
                searched: 3,
                contacts: 2,
                kept: 1,
                solve_ms: 12.345,
            },
            format!(
                "ContactDiscovery pairs {} searched {} contacts {} kept {} solve_ms {:.2}",
                4, 3, 2, 1, 12.345
            ),
        ),
    ]
}

#[test]
fn bool_sites_render_their_lines_unchanged() {
    for (record, line) in cases() {
        assert_eq!(record.render(), line, "{}", record.site());
        assert!(
            line.starts_with(record.site()),
            "{}: the site is the line's first word",
            record.site()
        );
    }
    let relation = BoolDecision::RelationUndecided {
        operand: 1,
        probes: 7,
        inside: 3,
        outside: 2,
        on_boundary: 2,
    };
    assert_eq!(relation.kind(), DecisionKind::Undecided);
    assert_eq!(
        relation.render(),
        format!(
            "Undecided {} {}",
            "BoolError::RelationUndecided",
            format_args!("operand {} probes {} in {} out {} on {}", 1, 7, 3, 2, 2)
        )
    );
}

/// Records of the sites that wrote no shadow line before (the
/// lists that only drained).
pub(super) fn sites_new_to_the_shadow_file() -> Vec<BoolDecision> {
    let face = FaceHandle::default();
    vec![
        BoolDecision::ChartWalkFallback(ChartWalkFallbackEvent {
            operand_a: true,
            face,
            reason: ChartWalkFallbackReason::OrbitCollision,
        }),
        BoolDecision::PropagationDecline(PropagationDecline {
            component_size: 167,
            reason: PropagationDeclineReason::AuditsInconclusive,
        }),
    ]
}

/// One record of every site: the golden cases, the undecided relation
/// and the sites new to the shadow file.
pub(super) fn every_site() -> Vec<BoolDecision> {
    let mut all: Vec<BoolDecision> = cases().into_iter().map(|(r, _)| r).collect();
    all.push(BoolDecision::RaysDisputed {
        votes: RayVotes {
            inside: 1,
            outside: 1,
        },
        settled: PointClassification::Outside,
    });
    all.push(BoolDecision::TouchesDisagree {
        probed: Some(crate::operation::contact_sides::Relation::Apart),
    });
    all.push(BoolDecision::ImprintFaceUndecided {
        face: FaceHandle::default(),
    });
    all.push(BoolDecision::RaysUndecided {
        votes: RayVotes::default(),
    });
    all.push(BoolDecision::RelationUndecided {
        operand: 0,
        probes: 1,
        inside: 0,
        outside: 0,
        on_boundary: 1,
    });
    all.extend(sites_new_to_the_shadow_file());
    all
}

/// Sites that wrote no shadow line before render a line beginning with
/// their site name.
#[test]
fn sites_new_to_the_shadow_file_lead_with_their_name() {
    for r in sites_new_to_the_shadow_file() {
        assert!(r.render().starts_with(r.site()), "{}", r.render());
    }
}

/// The contact discovery's solve time is a measurement of the run: two
/// runs that decided alike compare equal.
#[test]
fn a_solve_time_does_not_make_two_logs_differ() {
    let at = |ms: f64| {
        popkern_core::decision::record(|| {
            popkern_core::decision::emit(BoolDecision::ContactDiscovery {
                pairs: 4,
                searched: 3,
                contacts: 2,
                kept: 1,
                solve_ms: ms,
            })
        })
        .1
    };
    assert_eq!(at(1.0), at(250.0));
    assert_ne!(at(1.0).rendered(), at(250.0).rendered());
}
