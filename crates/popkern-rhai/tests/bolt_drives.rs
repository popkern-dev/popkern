//! Screw heads with a drive (PK-1416): pan and button heads, any drive
//! in any head, the drive's size a parameter, emitted back to script,
//! and mistakes explained.

use popkern_rhai::{ScriptHost, to_rhai};

fn run(script: &str) -> popkern_rhai::RunOutcome {
    ScriptHost::new()
        .run(script, "bolt_drives.rhai")
        .unwrap_or_else(|e| panic!("{e}\n{script}"))
}

fn error(script: &str) -> String {
    match ScriptHost::new().run(script, "bolt_drives.rhai") {
        Ok(_) => panic!("must fail:\n{script}"),
        Err(e) => e.to_string(),
    }
}

/// The served volume in mm³ (the scripts are in millimetres; the kernel
/// holds metres).
fn volume(outcome: popkern_rhai::RunOutcome) -> f64 {
    let part = outcome.model.expect("model").to_part().expect("part");
    popkern_measure::body_volume(part.brep(), &part.tolerance()).expect("volume") * 1e9
}

/// The volume of one bolt.
fn bolt(args: &str) -> f64 {
    volume(run(&format!(
        "let m = model();\nlet b = m.bolt({args});\nm.assert_watertight();\nm"
    )))
}

/// Every head with its standard drive, none and a chosen one serves
/// watertight; a recess takes material out of the head.
#[test]
fn every_head_takes_a_drive() {
    for head in ["hex", "socket", "countersunk", "pan", "button"] {
        let with = |drive: &str| {
            bolt(&format!(
                r#""M5", 12.0, #{{ head: "{head}", drive: {drive}, cosmetic_thread: true }}"#
            ))
        };
        let plain = with(r#""none""#);
        let torx = with(r#""T20""#);
        assert!(
            torx < plain - 0.5,
            "{head}: a T20 takes material ({plain} -> {torx})"
        );
        let standard = with(r#""standard""#);
        if head == "hex" {
            assert!(
                (standard - plain).abs() <= 1e-12 * plain,
                "a hex head's standard drive is none"
            );
        } else {
            assert!(
                standard < plain - 0.3,
                "{head}: its standard drive ({plain} -> {standard})"
            );
        }
    }
}

/// Pan and button heads serve with a real thread and their standard
/// drive when none is named.
#[test]
#[ignore = "known gap: PK-1428 the domed head and thread union leaves a face winding -1 in its chart"]
fn pan_and_button_heads_serve_with_real_threads() {
    for head in ["pan", "button"] {
        let v = bolt(&format!(r#""M4", 8.0, #{{ head: "{head}" }}"#));
        assert!(v > 0.0, "{head}");
    }
}

/// The drive's size is a parameter: the recess follows it. A head
/// without `drive` keeps the geometry it always had.
#[test]
fn a_drive_follows_its_size_and_old_heads_keep_theirs() {
    let sized = |s: f64| {
        volume(run(&format!(
            r#"let m = model();
let s = m.param("across", {s});
let b = m.bolt("M6", 12.0, #{{ head: "button", drive: #{{ style: "hex", size: p("across") }}, cosmetic_thread: true }});
m.assert_watertight();
m"#
        )))
    };
    assert!(sized(4.0) < sized(3.0) - 1e-3, "a wider socket takes more");
    let before = bolt(r#""M6", 12.0, #{ head: "socket", cosmetic_thread: true }"#);
    let standard =
        bolt(r#""M6", 12.0, #{ head: "socket", drive: "standard", cosmetic_thread: true }"#);
    assert!(
        (before - standard).abs() <= 1e-12 * before,
        "{before} vs {standard}"
    );
}

/// The bolt and its drive emit back to script and build the same.
#[test]
fn drives_emit_back_to_script() {
    for drive in [
        r#""standard""#,
        r#""none""#,
        r#""PH2", drive_depth: 2.0"#,
        r#"#{ style: "torx", size: 3.86, pin: true }"#,
    ] {
        let script = format!(
            "let m = model();\nlet b = m.bolt(\"M5\", 10.0, #{{ head: \"pan\", drive: {drive}, cosmetic_thread: true, label: \"screw\" }});\nm"
        );
        let first = volume(run(&script));
        let mut model = run(&script).model.expect("model");
        let emitted = to_rhai(&mut model).expect("emit");
        assert!(emitted.contains("drive:"), "{emitted}");
        assert!(
            (volume(run(&emitted)) - first).abs() < 1e-9,
            "{drive}: {emitted}"
        );
    }
}

/// Mistakes name what is wrong and what would do.
#[test]
fn mistakes_are_explained() {
    let e = error(r#"let m = model(); m.bolt("M6", 10.0, #{ head: "pan", drive_depth: 2.0 }); m"#);
    assert!(e.contains("a depth needs a 'drive'"), "{e}");
    let e = error(
        r#"let m = model(); m.bolt("M6", 10.0, #{ drive: "standard", drive_depth: 2.0 }); m"#,
    );
    assert!(e.contains("not 'standard' or 'none'"), "{e}");
    let e = error(r#"let m = model(); m.bolt("M12", 20.0, #{ head: "pan" }); m"#);
    assert!(e.contains("ISO 14583") && e.contains("M2 to M10"), "{e}");
    let e = error(
        r#"let m = model(); m.bolt("M5", 10.0, #{ head: "pan", drive: "T20", drive_depth: 9.0 }); m"#,
    );
    assert!(e.contains("drive depth"), "{e}");
}
