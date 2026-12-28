//! An imprint's two distances, the kinds of body it takes, and that no line
//! is left out without a word.

use popkern_core::constructors::BRepBuilder;
use popkern_core::decision::record;
use popkern_core::geometry::curve::CurveOnEdge;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, BodyKind};

use super::{FaceClass, ImprintOptions, ImprintResult, imprint, imprint_with_options};
use crate::decision::BoolDecision;
use crate::error::BoolError;
use crate::options::Fit;
use crate::sub_tolerance::{SubToleranceFeature, SubToleranceKind};

/// A block from `at`, `size` along each axis.
fn block(at: [f64; 3], size: [f64; 3]) -> BRep {
    let [x, y, z] = at;
    let [w, d, h] = size;
    let base = [(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)];
    let base = base.map(|(dx, dy)| Point3::new(x + dx, y + dy, z));
    BRep::prism(&base, Vec3::new(0.0, 0.0, 1.0), h).expect("block")
}

fn plate() -> BRep {
    block([0.0; 3], [0.04, 0.04, 0.005])
}

/// A block on the plate, `gap` above it.
fn resting(gap: f64) -> BRep {
    block([0.01, 0.01, 0.005 + gap], [0.02, 0.02, 0.01])
}

fn left_out(log: &popkern_core::decision::DecisionLog) -> Vec<SubToleranceFeature> {
    BoolDecision::sub_tolerance(log)
        .into_iter()
        .filter(|f| f.kind == SubToleranceKind::OutlineNotDrawn)
        .collect()
}

fn sound(r: &ImprintResult) {
    let faults = r.imprinted_target.validate_all();
    assert!(faults.is_empty(), "{faults:?}");
}

#[test]
fn a_round_cap_is_drawn_on_all_over() {
    // One vertex bounds the cap: a search sized from corners covers a metre
    // round it, and the far side of a big one is beyond that.
    let post = BRep::cylinder(5.0, 1.0).expect("post");
    let top = post.extent_box().expect("a box").max.z;
    let key = block([-4.0, -1.0, top - 0.2], [1.0, 1.0, 1.0]);
    let r = imprint(&post, &key).expect("imprint");
    sound(&r);
    assert_eq!(r.curves.len(), 4);
    assert_eq!(r.imprinted_target.faces.len(), post.faces.len() + 1);
}

#[test]
fn a_face_with_no_surface_is_named_not_passed_over() {
    let mut tool = resting(-0.001);
    for face in tool.faces.keys().collect::<Vec<_>>() {
        tool.set_face_surface(face, None);
    }
    let error = imprint(&plate(), &tool)
        .map(|_| ())
        .expect_err("no surface");
    assert!(matches!(error, BoolError::CoreError(_)), "{error}");
    assert!(error.to_string().contains("surface"), "{error}");
}

#[test]
fn a_tool_a_little_off_draws_only_within_the_reach_asked_for() {
    let gap = 2e-6;
    let (plate, tool) = (plate(), resting(gap));
    let plain = imprint(&plate, &tool).expect("imprint");
    assert!(plain.curves.is_empty(), "the bodies do not touch");
    assert_eq!(plain.imprinted_target.faces.len(), 6);

    let options = ImprintOptions {
        reach: Fit::Within(5e-6),
        ..ImprintOptions::default()
    };
    let r = imprint_with_options(&plate, &tool, &options).expect("imprint");
    sound(&r);
    assert_eq!(r.imprinted_target.faces.len(), 7);
    let on: Vec<_> = r.faces_classified(FaceClass::OnOpposed).collect();
    assert_eq!(on.len(), 1, "the patch the tool rests on");
    for e in r.imprinted_target.face_edges(on[0]) {
        let own = r.imprinted_target.edges[e].tolerance;
        assert!(own.is_some_and(|t| t >= gap), "the gap is said: {own:?}");
    }
    let too_far = ImprintOptions {
        reach: Fit::Within(4e-3),
        ..options
    };
    let error = imprint_with_options(&plate, &tool, &too_far)
        .map(|_| ())
        .expect_err("swallows the plate");
    assert!(matches!(error, BoolError::FitTooLarge { .. }), "{error}");
}

#[test]
fn an_outline_too_small_is_left_out_whole_and_said_so() {
    // The tool's corner stands 3e-6 inside the plate's: a nick.
    let nick = 3e-6;
    let tool = block([0.04 - nick, 0.04 - nick, -0.01], [0.02, 0.02, 0.03]);
    let drawn = imprint(&plate(), &tool).expect("imprint");
    sound(&drawn);
    assert!(drawn.imprinted_target.faces.len() > 6, "the nick is real");

    // Down the plate's wall it is long, across its top it is short.
    let shallow = block([0.04 - nick, 0.04 - nick, 0.005 - nick], [0.02, 0.02, 0.03]);
    let options = ImprintOptions {
        shortest: 1e-4,
        ..ImprintOptions::default()
    };
    let (r, log) = record(|| imprint_with_options(&plate(), &shallow, &options));
    let r = r.expect("imprint");
    assert_eq!(r.imprinted_target.faces.len(), 6);
    let said = left_out(&log);
    assert_eq!(said.len(), 1, "one outline: {said:?}");
    assert!(said[0].measured_width > nick && said[0].measured_width < 1e-4);
    assert!(
        said[0]
            .location
            .distance_to(&Point3::new(0.04, 0.04, 0.005))
            < 1e-5
    );
}

#[test]
fn a_short_piece_of_a_long_outline_stays() {
    // The tool overlaps the plate's edge by a hair: two pieces of its
    // outline are 3e-6 long and the third is 0.02.
    let hair = 3e-6;
    let tool = block([0.01, 0.04 - hair, -0.01], [0.02, 0.02, 0.03]);
    let options = ImprintOptions {
        shortest: 1e-4,
        ..ImprintOptions::default()
    };
    let (r, log) = record(|| imprint_with_options(&plate(), &tool, &options));
    let r = r.expect("imprint");
    sound(&r);
    assert!(left_out(&log).is_empty());
    let plain = imprint(&plate(), &tool).expect("imprint");
    assert_eq!(
        r.imprinted_target.faces.len(),
        plain.imprinted_target.faces.len()
    );
    assert!(r.imprinted_target.faces.len() > 6);
}

#[test]
fn a_distance_that_is_none_is_refused() {
    for shortest in [f64::NAN, -1.0, f64::INFINITY] {
        let options = ImprintOptions {
            shortest,
            ..ImprintOptions::default()
        };
        let r = imprint_with_options(&plate(), &resting(0.0), &options);
        assert!(matches!(r, Err(BoolError::DegenerateInput(_))));
    }
}

/// A straight wire along the plate's top.
fn wire() -> BRep {
    let ends = [
        Point3::new(-0.01, 0.02, 0.005),
        Point3::new(0.05, 0.02, 0.005),
    ];
    let mut b = BRepBuilder::new();
    let [from, to] = ends.map(|p| b.add_vertex(p));
    let (edge, _, _) = b.add_edge(from, to);
    let segment = CurveOnEdge::line_segment(ends[0], ends[1], 1e-9).expect("segment");
    b.set_edge_curve(edge, segment);
    b.build_unchecked()
}

/// A square of one face across the plate, inside its height.
fn sheet() -> BRep {
    let mut quad = BRep::sheet_quad(-0.01, 0.05, -0.01, 0.05, 0.002).expect("quad");
    // The constructor's quad has a face on each side.
    let back = quad.faces.keys().last().expect("a back face");
    quad.retire_faces_to_boundary(&[back]).expect("one face");
    quad.settle_open_shells();
    quad
}

/// A plate beside a sheet: lumps of two kinds.
fn general() -> BRep {
    let mut body = plate();
    let mut sheet = block([0.1, 0.0, 0.0], [0.01; 3]);
    let face = sheet.faces.keys().next().expect("a face");
    sheet.retire_faces_to_boundary(&[face]).expect("retires");
    sheet.settle_open_shells();
    body.append_body(&sheet);
    body
}

/// One body of each kind.
fn one_of(kind: BodyKind) -> BRep {
    match kind {
        BodyKind::Empty => BRep::new(),
        BodyKind::Acorn => {
            let mut body = BRep::new();
            let space = body.outside;
            body.make_acorn(space, Point3::new(0.02, 0.02, 0.005))
                .expect("acorn");
            body
        }
        BodyKind::Wire => wire(),
        BodyKind::Sheet => sheet(),
        BodyKind::Solid => plate(),
        _ => general(),
    }
}

const KINDS: [BodyKind; 6] = [
    BodyKind::Empty,
    BodyKind::Acorn,
    BodyKind::Wire,
    BodyKind::Sheet,
    BodyKind::Solid,
    BodyKind::General,
];

#[test]
fn every_kind_of_body_has_its_rule() {
    for kind in KINDS {
        let body = one_of(kind);
        assert_eq!(body.body_kind(), kind);
        let faced = matches!(kind, BodyKind::Sheet | BodyKind::Solid);
        let crossing = block([0.015, 0.015, -0.01], [0.01, 0.01, 0.03]);
        for (operand, r) in [
            (0, imprint(&body, &crossing)),
            (1, imprint(&crossing, &body)),
        ] {
            match r {
                Ok(r) => {
                    assert!(faced, "{kind:?} as {operand}");
                    assert!(!r.curves.is_empty(), "{kind:?} as {operand}");
                    sound(&r);
                }
                Err(BoolError::UnsupportedBodyKind {
                    operand: named,
                    kind: found,
                    ..
                }) => {
                    assert!(!faced, "{kind:?} as {operand}");
                    assert_eq!((named, found), (operand, kind));
                }
                Err(other) => panic!("{kind:?} as {operand}: {other}"),
            }
        }
    }
}
