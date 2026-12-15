use super::*;

/// Each bool site's line is the text it wrote before decision records
/// existed.
#[test]
fn bool_sites_render_their_lines_unchanged() {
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
