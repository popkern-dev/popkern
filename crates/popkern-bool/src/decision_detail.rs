//! How each bool decision names its site, its kind and its shadow line,
//! and typed readers of a log.

use popkern_core::decision::{DecisionDetail, DecisionKind, DecisionLog};

use super::*;

impl BoolDecision {
    /// The merge fallbacks of `log`, in order.
    pub fn merge_fallbacks(log: &DecisionLog) -> Vec<MergeFallbackEvent> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::MergeFallback(e) => Some(e.clone()),
                _ => None,
            })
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

    /// The complex rescues of `log`, in order.
    pub fn complex_rescues(log: &DecisionLog) -> Vec<ComplexRescueEvent> {
        log.details::<Self>()
            .filter_map(|d| match d {
                Self::ComplexRescue(e) => Some(e.clone()),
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
            Self::MissedContact { .. } => "MissedContact",
            Self::ContactSidesDecided { .. } => "ContactSidesDecided",
            Self::ContactSidesContradicted { .. } => "ContactSidesContradicted",
            Self::TouchesDisagree { .. } => "TouchesDisagree",
            Self::ImprintFaceUndecided { .. } => "ImprintFaceUndecided",
            Self::UndecidedContact { .. } => "UndecidedContact",
            Self::ImprintFallback { .. } => "ImprintFallback",
            Self::MergeFallback(_) => "MergeFallback",
            Self::PrimaryFallback { .. } => "PrimaryFallback",
            Self::VertexTableFallback { .. } => "VertexTableFallback",
            Self::PartitionFallback { .. } | Self::PartitionFallbackSheet { .. } => {
                "PartitionFallback"
            }
            Self::GlueAtTouchesFallback { .. } => "GlueAtTouchesFallback",
            Self::GeneralDeclined { .. } => "GeneralDeclined",
            Self::CoincidentGlueDeclined { .. } => "CoincidentGlueDeclined",
            Self::IdentityRepair { .. } => "IdentityRepair",
            Self::PerturbationFallback { .. } => "PerturbationFallback",
            Self::PerturbationServed { .. } => "PerturbationServed",
            Self::SubTolerance(_) => "SubTolerance",
            Self::ChartWalkFallback(_) => "ChartWalkFallback",
            Self::PropagationDecline(_) => "PropagationDecline",
            Self::ComplexRescue(_) => "ComplexRescue",
            Self::ComplexShadow(_) => "ComplexShadowEvent",
            Self::ResolutionShadow(_) => "ResolutionShadow",
            Self::ShortcutOracle { .. } => "ShortcutOracle",
            Self::SubsumedPass { .. } => "SubsumedPass",
            Self::ContactDiscovery { .. } => "ContactDiscovery",
        }
    }

    fn kind(&self) -> DecisionKind {
        use DecisionKind::{Declined, FellBack, Observed, Resolved, Undecided};
        match self {
            Self::RelationUndecided { .. }
            | Self::RaysUndecided { .. }
            | Self::ImprintFaceUndecided { .. } => Undecided,
            Self::PinchFaceSplit { .. }
            | Self::RaysDisputed { .. }
            | Self::ContactSidesDecided { .. }
            | Self::IdentityRepair { .. }
            | Self::PerturbationServed { .. }
            | Self::SubTolerance(_) => Resolved,
            Self::TangentPinchUnmet { .. }
            | Self::ContactCurveUnmarked { .. }
            | Self::ContactSidesContradicted { .. }
            | Self::UndecidedContact { .. }
            | Self::GeneralDeclined { .. }
            | Self::CoincidentGlueDeclined { .. } => Declined,
            Self::TouchingUnionAnswer { .. } => FellBack {
                from: "boolean pipeline",
                to: "answer from where the operands touch",
            },
            Self::ImprintFallback { .. } => FellBack {
                from: "partition imprint",
                to: "split along the intersection curves",
            },
            Self::MergeFallback(_) => FellBack {
                from: "cellular selection",
                to: "graph-merge selection",
            },
            Self::PrimaryFallback { .. } => FellBack {
                from: "cell complex",
                to: "cellular classifier",
            },
            Self::VertexTableFallback { .. } => FellBack {
                from: "vertex table",
                to: "graph identity",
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
            Self::PerturbationFallback { .. } => FellBack {
                from: "unperturbed boolean",
                to: "perturbed retries",
            },
            Self::ChartWalkFallback(_) => FellBack {
                from: "chart substrate walk",
                to: "3D-Newell walk",
            },
            Self::PropagationDecline(_) => FellBack {
                from: "verdict propagation",
                to: "per-fragment classification",
            },
            Self::ComplexRescue(e) => match e.outcome {
                ComplexRescueOutcome::Served | ComplexRescueOutcome::NonManifold => Resolved,
                _ => Declined,
            },
            Self::MissedContact { .. }
            | Self::TouchesDisagree { .. }
            | Self::ComplexShadow(_)
            | Self::ResolutionShadow(_)
            | Self::ShortcutOracle { .. }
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
            Self::UndecidedContact { contact: c, reason } => format!(
                "UndecidedContact faces {:?} {:?} at {:?} gap {:.3e}: {reason}",
                c.face_a, c.face_b, c.point, c.gap
            ),
            Self::ImprintFallback { declined } => format!("ImprintFallback {declined}"),
            Self::MergeFallback(e) => {
                format!("MergeFallback {:?} {}", e.operation, e.reason.debug_line())
            }
            Self::PrimaryFallback {
                operation,
                declined,
            } => match declined {
                Some(e) => format!("PrimaryFallback {operation:?} {e}"),
                None => format!("PrimaryFallback {operation:?} no error"),
            },
            Self::VertexTableFallback { decline } => format!("VertexTableFallback {decline:?}"),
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
            Self::PerturbationFallback {
                operation,
                declined,
            } => format!("PerturbationFallback {operation:?} {declined}"),
            Self::PerturbationServed { operation, offset } => {
                format!("PerturbationServed {operation:?} offset {offset:?}")
            }
            Self::SubTolerance(feature) => format!("SubTolerance {feature}"),
            Self::ChartWalkFallback(e) => format!(
                "ChartWalkFallback {} {:?} {}",
                if e.operand_a { "A" } else { "B" },
                e.face,
                e.reason
            ),
            Self::PropagationDecline(d) => {
                format!("PropagationDecline {} {:?}", d.component_size, d.reason)
            }
            Self::ComplexRescue(e) => format!("ComplexRescue {:?} {:?}", e.operation, e.outcome),
            Self::ComplexShadow(e) => format!("{e:?}"),
            Self::ResolutionShadow(s) => format!("{s:?}"),
            Self::ShortcutOracle {
                shortcut,
                operation,
                verdict,
            } => format!("ShortcutOracle {shortcut} {operation:?} {verdict}"),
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
