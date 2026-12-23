//! The fillet ladders: which rung closes a corner, in the log, and what a
//! pass that did not serve leaves behind.
//!
//! A rung no scene here reaches by itself is reached by forcing the ones
//! before it to decline, as each test says.

use popkern_blend::{
    BlendError, BlendResult, ContinuityLevel, CornerCapPreference, CornerConstruction,
    FilletOptions, FilletRadius, FilletSpec, fillet_edges,
};
use popkern_core::attempt::{AttemptLog, AttemptOutcome, Evidence, with_forced_decline};
use popkern_core::decision::{self, DecisionLog};
use popkern_core::topology::BRep;

/// Fillets of `radii`, in turn, on every edge at the highest vertex.
fn at_the_top(body: BRep, radii: &[f64]) -> (BRep, Vec<FilletSpec>) {
    let height = |v: &popkern_core::topology::Vertex| {
        v.position.x * 1e-3 + v.position.y * 1e-3 + v.position.z
    };
    let top = body
        .vertices
        .iter()
        .max_by(|a, b| height(a.1).total_cmp(&height(b.1)))
        .map(|(vertex, _)| vertex)
        .expect("a vertex");
    let edges = body.half_edges.values().filter(|he| he.origin == top);
    let specs = edges
        .zip(radii.iter().cycle())
        .map(|(he, &r)| FilletSpec {
            edge: he.edge,
            radius: FilletRadius::Constant(r),
        })
        .collect();
    (body, specs)
}

fn pyramid(sides: usize, height: f64) -> BRep {
    BRep::n_gonal_pyramid(sides, 1.0, height).expect("pyramid")
}

fn options(construction: CornerConstruction, continuity: ContinuityLevel) -> FilletOptions {
    FilletOptions {
        continuity,
        corner_cap: CornerCapPreference {
            construction,
            strict: false,
        },
        ..Default::default()
    }
}

/// Four like rounds at an apex, or three unlike ones at a cube's corner:
/// only three start from the direct apex.
#[derive(Clone, Copy)]
enum Scene {
    Apex,
    CubeCorner,
}

/// `scene`'s corner, with `forced` declining.
fn corner(
    scene: Scene,
    construction: CornerConstruction,
    forced: &'static [(&'static str, &'static str)],
) -> (Result<BlendResult, BlendError>, DecisionLog) {
    let (body, specs) = match scene {
        Scene::Apex => at_the_top(pyramid(4, 1.2), &[0.08]),
        Scene::CubeCorner => at_the_top(BRep::unit_cube().expect("cube"), &[0.15, 0.1, 0.1]),
    };
    let options = options(construction, ContinuityLevel::G1);
    decision::record(|| with_forced_decline(forced, || fillet_edges(&body, &specs, &options, None)))
}

/// Which rung of `ladder` served last.
fn served(log: &DecisionLog, ladder: &str) -> Option<&'static str> {
    log.climbs_of(ladder).filter_map(AttemptLog::served).last()
}

/// Each corner rung in turn, the ones before it forced to decline.
#[test]
fn each_corner_rung_closes_the_corner_when_it_is_reached() {
    const NO_APEX: &[(&str, &str)] = &[("fillet corner", "direct apex")];
    const NO_CAPS: &[(&str, &str)] = &[
        ("fillet corner", "direct apex"),
        ("fillet corner", "setback caps"),
    ];
    const MITRE: &[(&str, &str)] = &[
        ("fillet corner", "direct apex"),
        ("fillet corner", "setback caps"),
        ("fillet corner", "corner cut and covered"),
    ];
    for (scene, forced, rung) in [
        (Scene::CubeCorner, NO_APEX, "setback caps"),
        (Scene::Apex, NO_CAPS, "corner cut and covered"),
        (Scene::Apex, MITRE, "mitre"),
    ] {
        let (_, log) = corner(scene, CornerConstruction::Auto, forced);
        assert_eq!(
            served(&log, "fillet corner"),
            Some(rung),
            "{:#?}",
            log.rendered()
        );
    }
}

/// The caps after the KP20 one, which is forced to decline: the ball under
/// a tangent automatic request, a fit where the ball declines too.
#[test]
fn each_cap_serves_when_the_ones_before_it_decline() {
    const NO_KP20: &[(&str, &str)] = &[("setback cap", "KP20 cap")];
    const NO_BALL: &[(&str, &str)] =
        &[("setback cap", "KP20 cap"), ("setback cap", "rolling ball")];
    for (forced, rung) in [(NO_KP20, "rolling ball"), (NO_BALL, "fitted cap")] {
        let (result, log) = corner(Scene::Apex, CornerConstruction::Auto, forced);
        let result = result.expect("the corner serves");
        assert!(result.brep.validate_all().is_empty(), "{rung}");
        assert_eq!(served(&log, "setback cap"), Some(rung));
    }
}

/// The second pass of a steep apex, whose first the body gate declines.
fn steep_apex() -> (BRep, Vec<FilletSpec>) {
    at_the_top(pyramid(3, 3.0), &[0.04, 0.06, 0.05])
}

/// The whole fillet's second pass serves the steep apex, and only its
/// records stand.
#[test]
fn the_second_pass_serves_and_the_first_ones_records_do_not_stand() {
    let (body, specs) = steep_apex();
    // Forcing nothing still waits for the tests that force: it reaches
    // every thread.
    let (result, log) = decision::record(|| {
        with_forced_decline(&[], || {
            fillet_edges(&body, &specs, &Default::default(), None)
        })
    });
    result.expect("the steep apex serves");
    assert_eq!(
        served(&log, "whole fillet"),
        Some("direct apex excluded at the corners it served badly")
    );
    assert!(log.records().iter().any(|r| r.discarded));
}

/// The fitted caps, in the order they are listed.
const FITS: [&str; 13] = [
    "curvature-weighted on the corners border",
    "tangent on the corners border",
    "corner cells on the corners border",
    "curvature-weighted on the bridged border",
    "tangent on the bridged border",
    "corner cells on the bridged border",
    "tangent on flat-bowed bridges",
    "corner cells on flat-bowed bridges",
    "tangent on round-bowed bridges",
    "corner cells on round-bowed bridges",
    "corner patches on the bridged border",
    "corner patches on flat-bowed bridges",
    "corner patches on round-bowed bridges",
];

/// Every other cap and fit declining but `fit`.
fn only(fit: &str) -> &'static [(&'static str, &'static str)] {
    let mut forced = vec![("setback cap", "KP20 cap"), ("setback cap", "rolling ball")];
    forced.extend(
        FITS.into_iter()
            .filter(|f| *f != fit)
            .map(|f| ("fitted cap", f)),
    );
    Vec::leak(forced)
}

/// Fillets of `radii` at a base corner of a pyramid: unlike ones crease its
/// direct apex.
fn base_corner(radii: [f64; 3]) -> (BRep, Vec<FilletSpec>) {
    let body = pyramid(3, 0.8);
    let corner = body
        .vertices
        .keys()
        .find(|&v| body.half_edges.values().filter(|h| h.origin == v).count() == 3)
        .expect("a corner of three edges");
    let edges = body.half_edges.values().filter(|h| h.origin == corner);
    let specs = edges
        .zip(radii)
        .map(|(he, r)| FilletSpec {
            edge: he.edge,
            radius: FilletRadius::Constant(r),
        })
        .collect();
    (body, specs)
}

/// A first pass that built a body, badly, stands where the second
/// declines.
#[test]
fn the_first_pass_stands_when_the_second_declines() {
    const NO_SECOND: &[(&str, &str)] = &[(
        "whole fillet",
        "direct apex excluded at the corners it served badly",
    )];
    let (body, specs) = base_corner([0.08, 0.10, 0.12]);
    let (result, log) = decision::record(|| {
        with_forced_decline(NO_SECOND, || {
            fillet_edges(&body, &specs, &Default::default(), None)
        })
    });
    result.expect("the first pass serves");
    assert_eq!(
        served(&log, "whole fillet"),
        Some("direct apex where promoted")
    );
}

/// `scene`'s corner closed by `fit` alone, every other declining.
fn fitted_alone((body, specs): &(BRep, Vec<FilletSpec>), fit: &str) {
    let options = options(CornerConstruction::Fitted, ContinuityLevel::G2);
    let (result, log) = decision::record(|| {
        with_forced_decline(only(fit), || fillet_edges(body, specs, &options, None))
    });
    result.expect("the corner serves");
    // A first rung that serves leaves no climb.
    let expected = (fit != FITS[0]).then_some(fit);
    assert_eq!(
        served(&log, "fitted cap"),
        expected,
        "{:#?}",
        log.rendered()
    );
}

/// Each whole cap closes a square pyramid's apex.
#[test]
fn each_whole_fitted_cap_serves_alone() {
    let scene = at_the_top(pyramid(4, 1.2), &[0.08]);
    for fit in &FITS[..10] {
        fitted_alone(&scene, fit);
    }
}

/// The corner-patched caps are for a corner with a thin side.
#[test]
fn each_patched_fitted_cap_serves_alone() {
    let scene = base_corner([0.02, 0.10, 0.20]);
    for fit in &FITS[10..] {
        fitted_alone(&scene, fit);
    }
}

/// A cut corner's surfaces. The spline cap is asked first and accepted at
/// none of the cube and pyramid corners tried (3 to 8 sides, two radii),
/// so its climb shows it declining; the patches after it serve, and the
/// base patch, forced to stand in, is given to the fillet's gates.
#[test]
fn each_surface_is_asked_for_a_cut_corner() {
    const CUT: [(&str, &str); 2] = [
        ("fillet corner", "direct apex"),
        ("fillet corner", "setback caps"),
    ];
    const PATCHES: (&str, &str) = ("corner surface", "rational Gregory patches");
    const NO_PATCHES: &[(&str, &str)] = &[CUT[0], CUT[1], PATCHES];
    for (forced, rung) in [(&CUT[..], PATCHES.1), (NO_PATCHES, "base patch")] {
        let (_, log) = corner(Scene::Apex, CornerConstruction::Auto, forced);
        assert_eq!(served(&log, "corner surface"), Some(rung));
        let climb = log.climbs_of("corner surface").last().expect("a climb");
        let spline = &climb.attempts[0];
        assert_eq!(spline.rung, "polyhedral-net spline");
        assert!(matches!(
            spline.outcome,
            AttemptOutcome::Declined(Evidence::Reason(_))
        ));
    }
}
