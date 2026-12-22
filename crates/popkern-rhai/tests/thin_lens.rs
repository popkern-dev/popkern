//! Two balls of radius 5 m overlapping one resolution (1e-8 m) deep:
//! their common part is thinner than the tolerance and has no inside.
//! The same lens forty-five resolutions thick (the scene scaled as many
//! times: radius 225 m, 4.5e-7 deep, the balls either side of the origin
//! inside the size box) is two spherical caps meeting in a circle, each
//! cap's area 2 pi r h with h = 2.25e-7.

fn lens(scale: f64) -> Option<popkern_core::topology::BRep> {
    let (r, d) = (
        5.0 * scale,
        (10.0 - popkern_core::resolution::LINEAR) * scale,
    );
    let source = format!(
        "let m = model(#{{ unit: `m` }});\nlet lens = m.sphere({r:?}).translate({:?}, 0.0, 0.0);\n\
         lens = lens.intersect(m.tool(|m| m.sphere({r:?}).translate({:?}, 0.0, 0.0)));\nm",
        -d / 2.0,
        d / 2.0,
    );
    let mut host = popkern_rhai::ScriptHost::with_options(Default::default());
    let run = host.run(&source, "lens").ok()?;
    let parts = run.model?.to_parts_all().ok()?;
    parts.first().map(|p| p.brep().clone())
}

#[test]
fn a_lens_thinner_than_the_tolerance_has_no_inside() {
    let empty = lens(1.0).is_none_or(|b| b.faces.is_empty());
    assert!(empty, "a lens one resolution thick has no inside");
}

#[test]
fn a_lens_forty_five_resolutions_thick_is_two_caps() {
    let body = lens(45.0).expect("the lens builds");
    let errors = body.validate_all();
    assert!(errors.is_empty(), "{errors:?}");
    assert_eq!(body.faces.len(), 2);
    let area: f64 = body
        .faces
        .keys()
        .map(|f| popkern_measure::face_area(&body, f).unwrap())
        .sum();
    let want = 2.0 * (2.0 * std::f64::consts::PI * 225.0 * 2.25e-7);
    assert!((area - want).abs() < 1e-6 * want, "{area} want {want}");
}
