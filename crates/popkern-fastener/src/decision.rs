//! Decisions made in popkern-fastener (`docs/architecture/decision-records.md`):
//! one variant per site, emitted through `popkern_core::decision::emit`.

use popkern_core::decision::{DecisionDetail, DecisionKind, DecisionLog};

use crate::TapToolFallback;

/// A decision made in popkern-fastener.
#[derive(Debug)]
pub enum FastenerDecision {
    /// A tapped hole's one-tool cut declined; the bore, thread and
    /// chamfer were cut in sequence.
    TapToolFallback(TapToolFallback),
}

impl FastenerDecision {
    /// The tap-tool fallbacks of `log`, in order.
    pub fn tap_tool_fallbacks(log: &DecisionLog) -> Vec<&TapToolFallback> {
        log.details::<Self>()
            .map(|d| match d {
                Self::TapToolFallback(f) => f,
            })
            .collect()
    }
}

impl DecisionDetail for FastenerDecision {
    fn site(&self) -> &'static str {
        match self {
            Self::TapToolFallback(_) => "TapToolFallback",
        }
    }

    fn kind(&self) -> DecisionKind {
        match self {
            Self::TapToolFallback(_) => DecisionKind::FellBack {
                from: "one-tool tap cut",
                to: "sequential bore, thread and chamfer cuts",
            },
        }
    }

    fn render(&self) -> String {
        match self {
            Self::TapToolFallback(f) => format!("TapToolFallback {}", f.reason),
        }
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The fallback renders a line led by its site, carrying the typed
    /// decline's message.
    #[test]
    fn a_tap_tool_fallback_renders_its_decline() {
        let d = FastenerDecision::TapToolFallback(TapToolFallback {
            reason: crate::FastenerError::DrivePlacement {
                detail: "bit top in material".into(),
            },
        });
        assert_eq!(
            d.render(),
            "TapToolFallback drive recess placement: bit top in material"
        );
        assert!(matches!(d.kind(), DecisionKind::FellBack { .. }));
    }
}
