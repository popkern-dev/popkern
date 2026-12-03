//! The exact partition (plan §4.3a gate): a component the
//! canonical-order pass cannot prove minimal is searched for its fewest
//! vertices, past the size limit within a budget of visits, and
//! declined when that runs out.

use popkern_core::geometry::Point3;
use popkern_core::topology::VertexHandle;

use super::candidates::{CandidateVertex, Incidence, SourceKind};
use super::resolve::{ResolutionContext, ResolutionDecline, ResolutionOptions, resolve};
use super::tests::{TOL, cube, line, record, vertex};

fn options(exact_limit: usize) -> ResolutionOptions {
    ResolutionOptions {
        growth_cap: 10.0 * TOL,
        exact_limit,
        search_budget: super::partition::BUDGETED_SEARCH_VISITS,
    }
}

/// Two vertices a, b of one operand 1.8 tol apart; a point c between
/// them touching both; and a vertex d of the other operand that a, also
/// coinciding with another vertex of that operand, may not join,
/// touching only c. The canonical-order pass puts c with a, so d starts
/// a third vertex; the fewest is two, {a} and {b, c, d}. (Built on the
/// retired branch rule until PK-1130; the incompatibility is now two
/// vertices of one operand.)
fn early_join() -> Vec<CandidateVertex> {
    let c = cube();
    let vs: Vec<VertexHandle> = c.vertices.keys().take(4).collect();
    let mut a = vertex(0, vs[0], Point3::new(0.0, 0.0, 0.0));
    a.incidence.push(Incidence::Vertex {
        operand: 1,
        vertex: vs[2],
    });
    let b = vertex(0, vs[1], Point3::new(1.8 * TOL, 0.0, 0.0));
    let mid = CandidateVertex {
        position: Point3::new(0.9 * TOL, 0.0, 0.0),
        radius: TOL,
        zone: TOL,
        source: SourceKind::EdgeFaceHit,
        incidence: vec![],
        key: (SourceKind::EdgeFaceHit, 0, 0, 0, 0),
    };
    let d = vertex(1, vs[3], Point3::new(-0.5 * TOL, 1.2 * TOL, 0.0));
    vec![a, b, mid, d]
}

fn records() -> [crate::intersect::IntersectionRecord; 2] {
    [
        record(line(
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        )),
        record(line(
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-0.5 * TOL, 1.2 * TOL, 0.0),
        )),
    ]
}

#[test]
fn an_early_join_costing_a_vertex_is_searched_out() {
    let c = cube();
    let records = records();
    let ctx = ResolutionContext {
        operands: super::operands::Operands::two([&c, &c]),
        records: &records,
    };
    let cands = early_join();
    let res = resolve(&cands, &ctx, options(12)).expect("resolves");
    assert_eq!(res.groups.len(), 2, "{res:?}");
    assert_eq!(res.exact_partitions, 1);
    assert_eq!(res.groups[res.group_of[1]].anchor, 1, "{res:?}");
    assert_eq!(res.group_of[2], res.group_of[1], "{res:?}");
    assert_eq!(res.group_of[3], res.group_of[1], "{res:?}");
    assert_ne!(res.group_of[0], res.group_of[1], "{res:?}");
}

/// The same component over the search limit is searched within the
/// visit budget and settles at its fewest vertices. Failed when a
/// component past the limit declined on its size alone (the old rule:
/// the next test's decline with any budget), as a crowded triple point
/// of 13 candidates did (generated corpus CF-X3 6844).
#[test]
fn a_component_over_the_limit_is_searched_within_the_budget() {
    let c = cube();
    let records = records();
    let ctx = ResolutionContext {
        operands: super::operands::Operands::two([&c, &c]),
        records: &records,
    };
    let res = resolve(&early_join(), &ctx, options(0)).expect("searched within the budget");
    assert_eq!(res.groups.len(), 2, "{res:?}");
    assert_eq!(res.exact_partitions, 1);
}

/// The same component with no visits to spend: the pass made three
/// vertices against a lower bound of two and the search proved
/// nothing, so it declines rather than guess.
#[test]
fn a_component_whose_search_runs_out_declines_when_not_provably_minimal() {
    let c = cube();
    let records = records();
    let ctx = ResolutionContext {
        operands: super::operands::Operands::two([&c, &c]),
        records: &records,
    };
    let starved = ResolutionOptions {
        search_budget: 0,
        ..options(0)
    };
    match resolve(&early_join(), &ctx, starved) {
        Err(ResolutionDecline::CandidateResolutionAmbiguous {
            component: 0,
            members,
            vertices: 3,
            lower_bound: 2,
        }) => assert_eq!(members, vec![0, 1, 2, 3]),
        other => panic!("{other:?}"),
    }
}

/// Over the search limit, a pass that reaches the lower bound is
/// minimal by proof: two vertices of one operand stay two, no search.
#[test]
fn a_pass_reaching_the_lower_bound_is_minimal_without_search() {
    let c = cube();
    let vs: Vec<VertexHandle> = c.vertices.keys().take(2).collect();
    let cands = vec![
        vertex(0, vs[0], Point3::new(0.0, 0.0, 0.0)),
        vertex(0, vs[1], Point3::new(0.5 * TOL, 0.0, 0.0)),
    ];
    let ctx = ResolutionContext {
        operands: super::operands::Operands::two([&c, &c]),
        records: &[],
    };
    let res = resolve(&cands, &ctx, options(0)).expect("minimal by its bound");
    assert_eq!(res.groups.len(), 2);
    assert_eq!(res.exact_partitions, 0);
}
