//! The generated corpus checks itself (PK-1227, design §9): its operands
//! are valid, its contact placement is exact against closed forms, and
//! its oracles fail a scene whose expectation is wrong (negative
//! controls: a corpus that cannot fail measures nothing).

#[path = "generated_corpus/mod.rs"]
mod generated_corpus;

use generated_corpus::cells::LARGE_SCALE;
use generated_corpus::judge::judge;
use generated_corpus::operand::{KINDS, Kind, operand};
use generated_corpus::scene::{Cell, Config, Rung, draw, place};

#[test]
fn every_operand_kind_builds_valid_operands_whose_two_volumes_agree() {
    for kind in KINDS {
        for variant in 0..3u8 {
            let op = operand(kind, variant);
            // An inscribed tessellation loses up to area × chord.
            assert!(
                (op.volume - op.mesh_volume).abs() <= 1.5 * op.area * op.chord + 1e-9 * op.volume,
                "{kind:?}/{variant}: B-rep {} mesh {}",
                op.volume,
                op.mesh_volume
            );
            assert!(
                !op.relevant.is_empty(),
                "{kind:?}/{variant}: no relevant face"
            );
        }
    }
}

#[test]
fn an_external_sphere_touch_is_placed_at_the_closed_form_distance() {
    let cell = Cell {
        a: Kind::S,
        b: Kind::S,
        config: Config::E,
    };
    for index in 0..6 {
        let scene = draw(cell, 7, index, Rung::FREE).expect("a sphere pair always touches");
        let placed = place(&scene);
        let centre = |b: &popkern_core::topology::BRep| {
            b.faces
                .values()
                .find_map(|f| match f.surface.as_ref().map(|s| &s.geometry) {
                    Some(popkern_core::geometry::surface::SurfaceGeometry::Sphere {
                        center,
                        radius,
                        ..
                    }) => Some((*center, *radius)),
                    _ => None,
                })
                .expect("sphere")
        };
        let ((ca, ra), (cb, rb)) = (centre(&placed.a), centre(&placed.b));
        let gap = ca.distance_to(&cb) - ra - rb;
        assert!(
            gap.abs() <= 1e-12 * (ra + rb),
            "scene {index}: centres {gap} off tangency"
        );
    }
}

#[test]
fn the_oracles_fail_a_scene_whose_expectation_is_wrong() {
    // A real touch judged as if apart: the union's decline must fail.
    let cell = Cell {
        a: Kind::S,
        b: Kind::Y,
        config: Config::E,
    };
    let scene = draw(cell, 3, 0, Rung::FREE).expect("draw");
    assert!(
        judge(&scene).failures.is_empty(),
        "the true expectation passes"
    );
    let wrong = generated_corpus::scene::Scene {
        offset: 5.0,
        ..scene.clone()
    };
    assert!(
        !judge(&wrong).failures.is_empty(),
        "claiming apart must fail"
    );
    // The same geometry claimed as an internal touch must fail too.
    let flipped = generated_corpus::scene::Scene {
        cell: Cell {
            config: Config::I,
            ..cell
        },
        ..scene
    };
    assert!(
        !judge(&flipped).failures.is_empty(),
        "a flipped classification must fail"
    );
}

#[test]
fn a_containment_claimed_of_a_disjoint_pair_fails() {
    let cell = Cell {
        a: Kind::P,
        b: Kind::S,
        config: Config::D,
    };
    let scene = draw(cell, 5, 0, Rung::FREE).expect("draw");
    assert!(
        judge(&scene).failures.is_empty(),
        "disjoint passes as disjoint"
    );
    let wrong = generated_corpus::scene::Scene {
        cell: Cell {
            config: Config::N,
            ..cell
        },
        ..scene
    };
    assert!(
        !judge(&wrong).failures.is_empty(),
        "containment claimed of a disjoint pair must fail"
    );
}

/// A kernel panic is the scene's failure, not the pair's: a panicking
/// judge yields a `panic` failure carrying the message (PK-1260; before,
/// a mesher panic in one scene lost the NURBS ball pair's whole report).
#[test]
fn a_panicking_scene_is_recorded_as_a_panic_failure() {
    let v = generated_corpus::judge::caught(|| panic!("index out of bounds"));
    assert_eq!(v.failures.len(), 1);
    assert_eq!(v.failures[0].oracle, "panic");
    assert!(v.failures[0].detail.contains("index out of bounds"));
}

/// A tangent crossing's alignment flag is checked against the placed
/// geometry (negative control): the stored full tier held a cylinder pair
/// flagged opposed over an internal touch, drawn before a generator fix,
/// and the judge expected the union to pinch where the differences do.
/// Flipped, every drawn V scene fails its independent check.
#[test]
fn a_tangent_crossing_with_its_alignment_flipped_fails_its_check() {
    let mut checked = 0;
    for (a, b) in [(Kind::Y, Kind::Y), (Kind::S, Kind::Y), (Kind::Y, Kind::C)] {
        let cell = Cell {
            a,
            b,
            config: Config::V,
        };
        for index in 0..40 {
            let Ok(scene) = draw(cell, 7, index, Rung::FREE) else {
                continue;
            };
            assert!(
                generated_corpus::scene_check::check(&scene).is_ok(),
                "{a:?}{b:?}/{index}: a drawn scene meets its check"
            );
            let mut flipped = scene.clone();
            flipped.aligned = !flipped.aligned;
            assert!(
                generated_corpus::scene_check::check(&flipped).is_err(),
                "{a:?}{b:?}/{index}: aligned {} flipped still passes",
                scene.aligned
            );
            checked += 1;
            if checked % 3 == 0 {
                break;
            }
        }
    }
    assert!(checked >= 6, "only {checked} V scenes drawn");
}

/// A sphere steered onto its seam holding the other inside, touching it
/// (radii 1.15 and 0.9, centres 0.25 apart; the baseline's scene 696 of
/// SS-E, drawn before the steered normal took its hint from the nearest
/// triangle) is no external touch: its B lies outside A away from the
/// contact, but A lies inside B. Passed the check before A's side was read.
#[test]
fn an_external_touch_holding_the_other_inside_fails_its_check() {
    let scene: generated_corpus::scene::Scene =
        serde_json::from_str(r#"{"cell":{"a":"S","b":"S","config":"E"},"seed":1,"index":11099,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[-0.8510899893929686,-0.32897063503569396,0.40917496409151033,0.22873863270652106],[0.4968120093744296,-0.2526118894752733,0.8302801097443403,-0.08094072980193162],[-0.16977531415496783,0.9099261258915166,0.3784320125513132,0.06022654038446695],[0.0,0.0,0.0,1.0]],"scene":[[-0.4821250291088469,-0.870957902134397,0.09480395042635947,2.0103910287641273],[0.54474156302414,-0.21326448499848893,0.8110332230878993,2.7348451249351724],[-0.6861574788784354,0.44266306842561354,0.577267114974697,-1.312568888918559],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":{"Seam":0.0}},"aligned":false,"shift":0.0,"contact":[2.133060804763025,2.048285710246563,-0.7437206700070339],"curve":[],"curve_closed":false,"third":null}"#).expect("a scene descriptor");
    assert!(matches!(
        generated_corpus::scene_check::check(&scene),
        Err(generated_corpus::scene::Reject::WrongSide)
    ));
}

/// A cone's apex 9.8e-7 off a cylinder, 1.7e-4 from a touch of the two
/// at a thousandth scale (the baseline's scene 928 of YC-E), drawn at
/// 2^-7 of that so the apex sits 7.7e-9 off, within the 1e-8 resolution
/// as 9.8e-7 was within the 1e-6 it was found at: inside the ball the
/// check spares about the touch, a second contact at the resolution
/// (PK-1131), so the scene is no single touch. Passed the check before
/// operand vertices on the other body were read there.
#[test]
fn a_touch_beside_a_vertex_on_the_other_body_fails_its_check() {
    let scene: generated_corpus::scene::Scene =
        serde_json::from_str(r#"{"cell":{"a":"Y","b":"C","config":"E"},"seed":1,"index":10102110,"variant_a":1,"variant_b":1,"b_scale":1.0,"place_b":[[0.37050184456549745,0.5291975004105237,0.7633337335221195,-0.7017064754327565],[0.8981668363312405,0.005303212783828426,-0.43962280428669775,1.4750102570398123],[-0.23669541036592728,0.8484821044037544,-0.47334279461958867,0.41147252107021304],[0.0,0.0,0.0,1.0]],"scene":[[-0.000012368990739092366,0.000481041363905926,0.0008766106400675403,-0.00036504570964523975],[0.00011906547236680774,-0.0008697318696465968,0.00047894664443036243,-0.002446655151426948],[0.0009928093580129898,0.00011029814655088982,-0.0000465177117802803,0.0015076015444664508],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":-10.0,"rung":{"offset":-10.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[0.00010119785214422007,-0.0033256704783590787,0.001608783541539493],"curve":[],"curve_closed":false,"third":null}"#).expect("a scene descriptor");
    assert!(matches!(
        generated_corpus::scene_check::check(&scene.scaled_by_power_of_two(-7)),
        Err(generated_corpus::scene::Reject::SecondApproach(_))
    ));
}

/// A touch's neighbourhood is read on the exact surfaces: a cylinder that
/// leaves the tube holding it by 2.6e-3 inside the ball `check` spares
/// about the contact is a second contact, and a cone and a ball touching
/// beside the cone's rim are not (a point past a rim is on no face).
#[test]
fn a_cut_beside_the_contact_is_a_second_approach() {
    let scene = |json: &str| -> generated_corpus::scene::Scene {
        serde_json::from_str(json).expect("a scene descriptor")
    };
    let cut = scene(
        r#"{"cell":{"a":"Q","b":"Y","config":"I"},"seed":1,"index":10093042,"variant_a":2,"variant_b":2,"b_scale":0.2792127859756828,"place_b":[[0.8557552168012912,0.35062704156585295,-0.38045195050118064,0.3672152923246386],[-0.20075842552258683,0.9027600504665989,0.380421274199059,-0.39733861318143526],[0.47684280795568995,-0.24916855540842497,0.8429329555169922,-0.25670419899416946],[0.0,0.0,0.0,1.0]],"scene":[[0.7266139441301601,0.1595522956085011,0.6682628533456504,1.675452355103511],[-0.17009511269272282,0.9841569874004246,-0.0500267607283406,1.1609187952749096],[-0.6656574410563308,-0.07731810342331351,0.7422412559601894,2.302376738630251],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":-10.0,"rung":{"offset":-10.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":true,"shift":0.0,"contact":[1.844689809472238,0.37210533593770834,1.6972805182592017],"curve":[],"curve_closed":false,"third":null}"#,
    );
    assert!(generated_corpus::scene_check::check(&cut).is_ok());
    assert!(matches!(
        generated_corpus::scene_check::check_exact(&cut),
        Err(generated_corpus::scene::Reject::SecondApproach(_))
    ));
    let touch = scene(
        r#"{"cell":{"a":"C","b":"S","config":"E"},"seed":1,"index":10090001,"variant_a":2,"variant_b":0,"b_scale":1.0,"place_b":[[0.058046561142033076,-0.50112185324693,-0.863427753166382,-2.1009018071700494],[0.949703631397759,0.29431383066978906,-0.10696906836269982,-0.011375950941846073],[0.30772326731902067,-0.8137912860646992,0.49300114956830443,-0.8894040325720736],[0.0,0.0,0.0,1.0]],"scene":[[0.00036558766856194225,-0.0006564798301129914,0.000659833228361729,-0.0024824205816129557],[0.0003307446722773565,0.0007542650734362657,0.0005671791258097647,0.0010776780562565813],[-0.000870030814601177,0.000010882630610417833,0.0004928772159426825,0.002447027363055602],[0.0,0.0,0.0,1.0]],"scale":0.001,"offset":0.0,"rung":{"offset":0.0,"scale":0.001,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":[-0.003804025735236537,-0.00008897301838473601,0.002937703043387962],"curve":[],"curve_closed":false,"third":null}"#,
    );
    assert!(generated_corpus::scene_check::check_exact(&touch).is_ok());
}

/// The large rung is drawn, and in the size box, over every kind but the
/// blended ones (whose operands take minutes to build and are no larger):
/// at a thousand, every draw was refused and counted as a reject.
#[test]
fn the_large_rung_draws_scenes_that_fit_the_size_box() {
    let kinds: Vec<Kind> = KINDS
        .into_iter()
        .filter(|k| !matches!(k, Kind::L | Kind::G))
        .collect();
    let rung = Rung {
        scale: LARGE_SCALE,
        ..Rung::FREE
    };
    for a in kinds {
        for config in [Config::D, Config::E] {
            let cell = Cell {
                a,
                b: Kind::S,
                config,
            };
            let scene = (0..24)
                .find_map(|index| draw(cell, 1, index, rung).ok())
                .unwrap_or_else(|| panic!("{} drew nothing large", cell.name()));
            assert!(scene.box_exponent() <= 0, "{}", cell.name());
        }
    }
}
