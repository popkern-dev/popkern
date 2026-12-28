//! How each bool decision names its site, its kind and its shadow line,
//! and typed readers of a log.

use popkern_core::attempt::{AttemptLog, Rung};
use popkern_core::decision::{DecisionDetail, DecisionKind, DecisionLog};

use super::*;

impl BoolDecision {
    /// The booleans of `log` whose fragments the cell complex did not
    /// decide at the first try: each one's selection climb.
    pub fn selection_climbs(log: &DecisionLog) -> Vec<AttemptLog> {
        log.climbs_of(crate::complex::serve::SelectionRung::LADDER)
            .cloned()
            .collect()
    }

    /// The sub-tolerance features of `log`, in order.
    pub fn sub_tolerance(log: &DecisionLog) -> Vec<SubToleranceFeature> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::SubTolerance(f) => Some(*f),
                _ => None,
            })
            .collect()
    }

    /// The chart-walk fallbacks of `log`, in order.
    pub fn chart_walk_fallbacks(log: &DecisionLog) -> Vec<ChartWalkFallbackEvent> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::ChartWalkFallback(e) => Some(e.clone()),
                _ => None,
            })
            .collect()
    }

    /// The propagation declines of `log`, in order.
    pub fn propagation_declines(log: &DecisionLog) -> Vec<PropagationDecline> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::PropagationDecline(e) => Some(*e),
                _ => None,
            })
            .collect()
    }

    /// The complex shadow comparisons of `log`, in order.
    pub fn complex_shadows(log: &DecisionLog) -> Vec<ComplexShadowEvent> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::ComplexShadow(e) => Some(e.clone()),
                _ => None,
            })
            .collect()
    }
}

impl DecisionDetail for BoolDecision {
    fn site(&self) -> &'static str {
        match self {
            Self::RelationUndecided { .. } => "BoolError::RelationUndecided",
            Self::RaysDisputed { .. } => "RaysDisputed",
            Self::RaysUndecided { .. } => "RaysUndecided",
            Self::TouchingUnionAnswer { .. } => "TouchingUnionAnswer",
            Self::PinchFaceSplit { .. } => "PinchFaceSplit",
            Self::TangentPinchUnmet { .. } => "TangentPinchUnmet",
            Self::ContactCurveUnmarked { .. } => "ContactCurveUnmarked",
            Self::CurveGaveOut { .. } => "CurveGaveOut",
            Self::TraceInSharedArea { .. } => "TraceInSharedArea",
            Self::SamePlaceInPart { .. } => "SamePlaceInPart",
            Self::SamePlaceCut { .. } => "SamePlaceCut",
            Self::GapClosed(_) => "GapClosed",
            Self::MissedContact { .. } => "MissedContact",
            Self::ContactSidesDecided { .. } => "ContactSidesDecided",
            Self::ContactSidesContradicted { .. } => "ContactSidesContradicted",
            Self::TouchesDisagree { .. } => "TouchesDisagree",
            Self::ImprintFaceUndecided { .. } => "ImprintFaceUndecided",
            Self::VerticesUndecided { .. } => "VerticesUndecided",
            Self::UndecidedContact { .. } => "UndecidedContact",
            Self::ImprintFallback { .. } => "ImprintFallback",
            Self::PrimaryFallback { .. } => "PrimaryFallback",
            Self::PartitionFallback { .. } | Self::PartitionFallbackSheet { .. } => {
                "PartitionFallback"
            }
            Self::GlueAtTouchesFallback { .. } => "GlueAtTouchesFallback",
            Self::GeneralDeclined { .. } => "GeneralDeclined",
            Self::CoincidentGlueDeclined { .. } => "CoincidentGlueDeclined",
            Self::IdentityRepair { .. } => "IdentityRepair",
            Self::NudgeFallback { .. } => "NudgeFallback",
            Self::NudgeServed { .. } => "NudgeServed",
            Self::SheetFlattened { .. } => "SheetFlattened",
            Self::SubTolerance(_) => "SubTolerance",
            Self::TinyEdgeCollapsed(_) => "TinyEdgeCollapsed",
            Self::SliverCured(_) => "SliverCured",
            Self::SliverLeft { .. } => "SliverLeft",
            Self::ChartWalkFallback(_) => "ChartWalkFallback",
            Self::PropagationDecline(_) => "PropagationDecline",
            Self::ComplexShadow(_) => "ComplexShadowEvent",
            Self::ResolutionShadow(_) => "ResolutionShadow",
            Self::ShortcutOracle { .. } => "ShortcutOracle",
            Self::HistoryDisagreement(_) => "HistoryDisagreement",
            Self::SubsumedPass { .. } => "SubsumedPass",
            Self::ContactDiscovery { .. } => "ContactDiscovery",
        }
    }

    fn kind(&self) -> DecisionKind {
        use DecisionKind::{Declined, FellBack, Observed, Resolved, Undecided};
        match self {
            Self::RelationUndecided { .. }
            | Self::RaysUndecided { .. }
            | Self::VerticesUndecided { .. }
            | Self::ImprintFaceUndecided { .. } => Undecided,
            Self::PinchFaceSplit { .. }
            | Self::RaysDisputed { .. }
            | Self::ContactSidesDecided { .. }
            | Self::IdentityRepair { .. }
            | Self::NudgeServed { .. }
            | Self::SheetFlattened { .. }
            | Self::GapClosed(_)
            | Self::TinyEdgeCollapsed(_)
            | Self::SliverCured(_)
            | Self::SubTolerance(_) => Resolved,
            Self::TangentPinchUnmet { .. }
            | Self::ContactCurveUnmarked { .. }
            | Self::ContactSidesContradicted { .. }
            | Self::UndecidedContact { .. }
            | Self::CurveGaveOut { .. }
            | Self::GeneralDeclined { .. }
            | Self::SliverLeft { .. }
            | Self::CoincidentGlueDeclined { .. } => Declined,
            Self::TouchingUnionAnswer { .. } => FellBack {
                from: "boolean pipeline",
                to: "answer from where the operands touch",
            },
            Self::ImprintFallback { .. } => FellBack {
                from: "partition imprint",
                to: "split along the intersection curves",
            },
            Self::PrimaryFallback { .. } => FellBack {
                from: "cell complex",
                to: "cellular classifier",
            },
            Self::PartitionFallback { .. } => FellBack {
                from: "N-ary partition",
                to: "pairwise fold",
            },
            Self::PartitionFallbackSheet { .. } => FellBack {
                from: "complex sheet route",
                to: "planar split or imprint-and-trim",
            },
            Self::GlueAtTouchesFallback { .. } => FellBack {
                from: "glue at construction's touches",
                to: "detecting glue",
            },
            Self::NudgeFallback { .. } => FellBack {
                from: "as given",
                to: "one face nudged",
            },
            Self::ChartWalkFallback(_) => FellBack {
                from: "chart substrate walk",
                to: "3D-Newell walk",
            },
            Self::PropagationDecline(_) => FellBack {
                from: "verdict propagation",
                to: "per-fragment classification",
            },
            Self::MissedContact { .. }
            | Self::TraceInSharedArea { .. }
            | Self::SamePlaceInPart { .. }
            | Self::SamePlaceCut { .. }
            | Self::TouchesDisagree { .. }
            | Self::ComplexShadow(_)
            | Self::ResolutionShadow(_)
            | Self::ShortcutOracle { .. }
            | Self::HistoryDisagreement(_)
            | Self::SubsumedPass { .. }
            | Self::ContactDiscovery { .. } => Observed,
        }
    }

    fn render(&self) -> String {
        match self {
            Self::RelationUndecided {
                operand,
                probes,
                inside,
                outside,
                on_boundary,
            } => format!(
                "Undecided {} operand {operand} probes {probes} in {inside} out {outside} on {on_boundary}",
                self.site()
            ),
            Self::TouchingUnionAnswer { declined } => format!("TouchingUnionAnswer {declined}"),
            Self::PinchFaceSplit { faces } => format!("PinchFaceSplit {faces}"),
            Self::TangentPinchUnmet { unmet } => match unmet.first() {
                Some(at) => format!("TangentPinchUnmet {} at {:?}", unmet.len(), at.location),
                None => "TangentPinchUnmet 0".to_string(),
            },
            Self::ContactCurveUnmarked { error } => format!("ContactCurveUnmarked {error}"),
            Self::CurveGaveOut { faces, why, at } => {
                format!(
                    "CurveGaveOut {why:?} faces {:?} {:?} at {at:?}",
                    faces.0, faces.1
                )
            }
            Self::TraceInSharedArea { faces, at } => {
                format!(
                    "TraceInSharedArea faces {:?} {:?} at {at:?}",
                    faces.0, faces.1
                )
            }
            Self::SamePlaceInPart {
                faces,
                within,
                beyond,
            } => format!(
                "SamePlaceInPart faces {:?} {:?} one at {within:?} apart at {beyond:?}",
                faces.0, faces.1
            ),
            Self::SamePlaceCut { faces, gap } => {
                format!(
                    "SamePlaceCut faces {:?} {:?} gap {gap:.3e}",
                    faces.0, faces.1
                )
            }
            Self::GapClosed(f) => format!(
                "GapClosed faces {:?} {:?} gap {:.3e} at {:?}",
                f.kept, f.brought, f.gap, f.at
            ),
            Self::MissedContact { search, contacts } => match contacts.first() {
                Some(c) => format!(
                    "MissedContact {search} {} at {:?}",
                    contacts.len(),
                    c.location
                ),
                None => format!("MissedContact {search} 0"),
            },
            Self::RaysUndecided { votes } => {
                format!("RaysUndecided in {} out {}", votes.inside, votes.outside)
            }
            Self::RaysDisputed { votes, settled } => format!(
                "RaysDisputed in {} out {} settled {settled:?}",
                votes.inside, votes.outside
            ),
            Self::ContactSidesDecided {
                relation,
                forward,
                reverse,
            } => format!("ContactSidesDecided {relation:?} probes {forward:?} {reverse:?}"),
            Self::ContactSidesContradicted { sides, probed } => {
                format!("ContactSidesContradicted {sides:?} probes {probed:?}")
            }
            Self::TouchesDisagree { probed } => format!("TouchesDisagree probes {probed:?}"),
            Self::ImprintFaceUndecided { face } => format!("ImprintFaceUndecided {face:?}"),
            Self::VerticesUndecided { why } => format!("VerticesUndecided {why:?}"),
            Self::UndecidedContact { contact: c, reason } => format!(
                "UndecidedContact faces {:?} {:?} at {:?} gap {:.3e}: {reason}",
                c.face_a, c.face_b, c.point, c.gap
            ),
            Self::ImprintFallback { declined } => format!("ImprintFallback {declined}"),
            Self::PrimaryFallback {
                operation,
                declined,
            } => match declined {
                Some(e) => format!("PrimaryFallback {operation:?} {e}"),
                None => format!("PrimaryFallback {operation:?} no error"),
            },
            Self::PartitionFallback {
                bodies,
                expr,
                declined,
            } => match expr {
                Some(expr) => format!("PartitionFallback {bodies} bodies {expr:?}: {declined}"),
                None => format!("PartitionFallback {bodies} bodies (predicate): {declined}"),
            },
            Self::PartitionFallbackSheet { kind, declined } => {
                format!("PartitionFallback sheet {kind:?}: {declined}")
            }
            Self::GlueAtTouchesFallback { glue } => format!(
                "GlueAtTouchesFallback {:?}",
                glue.as_ref().map(|e| e.to_string())
            ),
            Self::GeneralDeclined { cause } => format!("GeneralDeclined: {cause}"),
            Self::CoincidentGlueDeclined { error } => format!("CoincidentGlueDeclined {error}"),
            Self::IdentityRepair { repaired } => format!("IdentityRepair {repaired}"),
            Self::NudgeFallback {
                operation,
                declined,
            } => format!("NudgeFallback {operation:?} {declined}"),
            Self::NudgeServed {
                operation,
                operand,
                face,
                step,
            } => format!("NudgeServed {operation:?} operand {operand} {face:?} by {step:.1e}"),
            Self::SheetFlattened { deviation } => {
                format!("SheetFlattened off_plane {deviation:.3e}")
            }
            Self::SubTolerance(feature) => format!("SubTolerance {feature}"),
            Self::SliverCured(sliver) => format!("SliverCured {sliver}"),
            Self::SliverLeft { sliver, why } => format!("SliverLeft {sliver}: {why}"),
            Self::TinyEdgeCollapsed(edge) => format!(
                "TinyEdgeCollapsed {:?} extent {:.3e} at {:?}",
                edge.reason, edge.extent, edge.at
            ),
            Self::ChartWalkFallback(e) => format!(
                "ChartWalkFallback {} {:?} {}",
                if e.operand_a { "A" } else { "B" },
                e.face,
                e.reason
            ),
            Self::PropagationDecline(d) => {
                format!("PropagationDecline {} {:?}", d.component_size, d.reason)
            }
            Self::ComplexShadow(e) => format!("{e:?}"),
            Self::ResolutionShadow(s) => format!("{s:?}"),
            Self::ShortcutOracle {
                shortcut,
                operation,
                verdict,
            } => format!("ShortcutOracle {shortcut} {operation:?} {verdict}"),
            Self::HistoryDisagreement(d) => format!("HistoryDisagreement {d}"),
            Self::SubsumedPass { pass, count, moved } => {
                format!("SubsumedPass {pass} {count} {moved:.3e}")
            }
            Self::ContactDiscovery {
                pairs,
                searched,
                contacts,
                kept,
                solve_ms,
            } => format!(
                "ContactDiscovery pairs {pairs} searched {searched} contacts {contacts} kept {kept} solve_ms {solve_ms:.2}"
            ),
        }
    }

    fn comparable(&self) -> String {
        match self {
            // The solve time measures the run, not the decision.
            Self::ContactDiscovery {
                pairs,
                searched,
                contacts,
                kept,
                ..
            } => format!(
                "ContactDiscovery pairs {pairs} searched {searched} contacts {contacts} kept {kept}"
            ),
            _ => self.render(),
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
