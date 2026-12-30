//! Two bodies slid along each other share an area that ends where one of
//! them curls away, and no curve crosses anywhere: found by the generated
//! corpus (LL-O 10102108, WW-O 10098072), which read them declined before
//! the shared area's ends were looked for.
//!
//! Each control turns its mechanism off and must see the scene fail.

#[path = "generated_corpus/mod.rs"]
mod generated_corpus;

use generated_corpus::judge::judge;
use generated_corpus::scene::Scene;
use popkern_core::mechanism::{Mechanism, with_disabled};

const ROUNDED_BOXES: &str = r#"{"cell":{"a":"L","b":"L","config":"O"},"seed":1,"index":10102108,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[1.0,0.0,0.0,1.4379864183178594],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scene":[[0.9580049072016787,-0.28531429558257204,0.028676654507171162,-1.8696031754962765],[0.054665200140819534,0.08354350054107652,-0.9950036177878487,-2.5510103908011836],[0.2814930082099147,0.9547859635821863,0.09563184655421565,-2.859759127245245],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.7189932091589297,"contact":null,"curve":[],"curve_closed":false,"third":null}"#;
const DOMES: &str = r#"{"cell":{"a":"W","b":"W","config":"O"},"seed":1,"index":10098072,"variant_a":0,"variant_b":0,"b_scale":1.0,"place_b":[[1.0,0.0,0.0,0.7076540708074798],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],"scene":[[0.13708369538413967,0.9545974094114643,-0.2644841137095946,1.8044596770436678],[-0.9471853225108705,0.04817707775682429,-0.3170472109935545,-2.1722950433485444],[-0.28991037456394514,0.2939774738372556,0.9107849469531537,1.3461989816587145],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.3538270354037397,"contact":null,"curve":[],"curve_closed":false,"third":null}"#;

/// How many of the scene's checks fail with `off` turned off; the switch is
/// the process's, so the tests here take turns with it.
fn failures(json: &str, off: &[Mechanism]) -> usize {
    let scene: Scene = serde_json::from_str(json).expect("a scene descriptor");
    with_disabled(off, || judge(&scene).failures.len())
}

#[test]
fn slid_rounded_boxes_are_served() {
    assert_eq!(failures(ROUNDED_BOXES, &[]), 0);
}

#[test]
fn slid_domes_are_served() {
    assert_eq!(failures(DOMES, &[]), 0);
}

#[test]
fn without_the_shared_areas_ends_the_boxes_are_not() {
    assert!(failures(ROUNDED_BOXES, &[Mechanism::SharedAreaEnds]) > 0);
}

/// The domes need it no longer: the curves they meet in, and pieces with
/// nothing between them, answer alone.
#[test]
fn without_the_same_places_the_boxes_are_not() {
    assert!(failures(ROUNDED_BOXES, &[Mechanism::SamePlaces]) > 0);
}
