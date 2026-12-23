//! One assembly authored in millimetres and in inches is one assembly in
//! the kernel, and what leaves it says so in its reader's unit: a STEP
//! file's geometry and placements read back in metres, a measured
//! section in the document's own unit.

use popkern_io::{StepDocument, import_step};
use popkern_live::{HostOptions, Session};

/// A bored block with a pin placed beside it, each literal `mm` in `unit`
/// (`per_unit` millimetres long).
fn authored(unit: &str, per_unit: f64) -> Session {
    let l = |mm: f64| format!("{:?}", mm / per_unit);
    let source = format!(
        r#"let a = assembly("pair", #{{ unit: "{unit}" }});
let block = a.part("block", |m| {{
    let b = m.profile(xy()).rect({w}, {w}).sketch("s").extrude(blind({h}));
    b.subtract(m.tool(|t| t.profile(xy()).circle({r}).sketch("b").extrude(blind({h}))));
}});
let pin = a.part("pin", |m| {{
    m.profile(xy()).circle({r}).sketch("s").extrude(blind({w}));
}});
a.ground(a.place(block, "block"));
a.place(pin, "pin").translate({x}, 0.0, 0.0);
a
"#,
        w = l(50.8),
        h = l(12.7),
        r = l(6.35),
        x = l(76.2),
    );
    let mut session = Session::new(HostOptions::default());
    let outcome = session.run(&source, "pair.rhai").outcome;
    assert!(outcome.is_served(), "{unit}: {outcome:?}");
    session
}

fn close(a: f64, b: f64, what: &str) {
    assert!(
        (a - b).abs() < 1e-9 * b.abs().max(1e-3),
        "{what}: {a} vs {b}"
    );
}

fn exported(session: &mut Session) -> StepDocument {
    let bytes = session.export_step("pair").expect("STEP");
    import_step(&bytes, &Default::default())
        .expect("imports")
        .document
}

/// The document's bodies' extents, lowest first.
fn extents(document: &StepDocument) -> Vec<[f64; 3]> {
    let shapes = document.products.iter().flat_map(|p| &p.shapes);
    let mut out: Vec<[f64; 3]> = shapes
        .flat_map(|s| &s.solids)
        .filter_map(|b| b.extent_box())
        .map(|b| [b.max.x - b.min.x, b.max.y - b.min.y, b.max.z - b.min.z])
        .collect();
    out.sort_by(|a, b| a[2].total_cmp(&b[2]));
    out
}

/// The farthest a placed part stands along x.
fn placed_x(document: &StepDocument) -> f64 {
    let children = document.products.iter().flat_map(|p| &p.children);
    children
        .map(|c| c.transform.matrix[0][3])
        .fold(0.0, f64::max)
}

#[test]
fn one_assembly_in_millimetres_and_in_inches_leaves_as_one() {
    let (mut mm, mut inch) = (authored("mm", 1.0), authored("in", 25.4));
    // A plane 6 mm up cuts the block and the pin; the measure is in the
    // document's unit.
    let (a, b) = (
        mm.section([0.0, 0.0, 1.0], 6e-3).expect("mm section"),
        inch.section([0.0, 0.0, 1.0], 6e-3).expect("in section"),
    );
    assert_eq!(a.bodies.len(), 2);
    for (x, y) in a.bodies.iter().zip(&b.bodies) {
        assert_eq!(x.body, y.body);
        close(y.area * 25.4 * 25.4, x.area, "section area");
    }
    let ring = 50.8 * 50.8 - std::f64::consts::PI * 6.35 * 6.35;
    close(a.bodies[0].area, ring, "the block's section in mm²");
    // The files say one geometry.
    let (mm, inch) = (exported(&mut mm), exported(&mut inch));
    let (a, b) = (extents(&mm), extents(&inch));
    assert_eq!(a.len(), 2, "{a:?}");
    for (x, y) in a.iter().zip(&b) {
        for k in 0..3 {
            close(y[k], x[k], "STEP extent");
        }
    }
    close(a[0][2], 12.7e-3, "the block's height in metres");
    close(placed_x(&mm), 76.2e-3, "the pin's place");
    close(placed_x(&inch), 76.2e-3, "the pin's place");
}
