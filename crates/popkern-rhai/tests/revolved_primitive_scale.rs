//! A revolved primitive's orientation is a fact of its shape, not its
//! size (FD3 S3): the revolve's canonical normal agreement read its
//! samples against a floor of one square unit, skipped every sample of
//! a millimetre ball's chart in metres and served the ball inside out
//! (a 5 mm ball read a signed volume of -5.3e-7 m³ and failed
//! `validate_all`; a 5 m ball was right).

use popkern_rhai::ScriptHost;

/// The ball's validation defects and its folded signed volume over r³.
fn ball(unit: &str) -> (usize, f64) {
    let source = format!("let m = model(#{{ unit: \"{unit}\" }});\nm.sphere(5.0);\nm");
    let mut model = ScriptHost::new()
        .run(&source, "ball.rhai")
        .expect("ball builds")
        .model
        .expect("model");
    let part = model.to_part().expect("part");
    let brep = part.brep();
    let faces: Vec<_> = brep.faces.keys().collect();
    let r = match unit {
        "mm" => 5e-3,
        "cm" => 5e-2,
        _ => 5.0,
    };
    let volume = brep
        .folded_wedge_volume(&faces)
        .expect("a ball encloses volume");
    (brep.validate_all().len(), volume / (r * r * r))
}

#[test]
fn a_millimetre_ball_faces_out_as_a_metre_ball_does() {
    let (defects, metre) = ball("m");
    assert_eq!(defects, 0, "the metre ball checks clean");
    assert!(metre > 0.0, "the metre ball faces out: {metre}");
    for unit in ["cm", "mm"] {
        let (defects, reading) = ball(unit);
        assert_eq!(defects, 0, "the {unit} ball checks clean");
        assert!(
            (reading - metre).abs() <= 1e-9 * metre,
            "the {unit} ball reads {reading} r³, the metre ball {metre} r³"
        );
    }
}
