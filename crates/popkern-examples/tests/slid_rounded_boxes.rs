//! A box with every edge rounded, and its copy slid along (PK-1466).
//!
//! They share four sides and the four rounds between them, and the
//! copy's end curls away from the shared sides tangentially, so no curve
//! crosses anywhere. Recorded failing state: three points of the part
//! inside agreed, and the cut was served empty, with no error (found by
//! the generated corpus, LL-O 10107153).

use popkern_bool::{BoolError, BoolOperation, boolean};
use popkern_core::geometry::Transform3;
use popkern_core::topology::BRep;
use popkern_measure::body_volume;

const SIZE: [f64; 3] = [2.0, 1.5, 1.2];
const ROUND: f64 = 0.2;

fn rounded_box() -> BRep {
    let [x, y, z] = SIZE;
    let source = format!(
        r#"let m = model(#{{ unit: `m` }}); let b = m.box({x}, {y}, {z}); b.fillet(edges(), {ROUND}); m"#
    );
    let mut host = popkern_rhai::ScriptHost::with_options(Default::default());
    let run = host.run(&source, "rounded box").expect("script");
    run.model.expect("model").to_parts_all().expect("parts")[0]
        .brep()
        .clone()
}

/// The volume of a rounded box `length` long: the box of its flat parts,
/// a slab on each side, a quarter rod on each edge and a ball's worth of
/// corners.
fn rounded_volume(length: f64) -> f64 {
    let r = ROUND;
    let [x, y, z] = [length - 2.0 * r, SIZE[1] - 2.0 * r, SIZE[2] - 2.0 * r];
    let pi = std::f64::consts::PI;
    x * y * z
        + 2.0 * r * (x * y + y * z + z * x)
        + pi * r * r * (x + y + z)
        + 4.0 / 3.0 * pi * r.powi(3)
}

/// Whatever is served has the right volume; a decline is an error, never
/// an empty body.
#[test]
fn a_slid_copy_is_served_right_or_declined() {
    let a = rounded_box();
    let whole = rounded_volume(SIZE[0]);
    assert!((body_volume(&a).expect("volume") - whole).abs() < 1e-6);
    let mut wrong = Vec::new();
    for slide in [0.05, 0.31, 0.6157, 0.9, 1.3] {
        let b = a
            .transform(&Transform3::translation(slide, 0.0, 0.0))
            .expect("slid copy");
        let common = rounded_volume(SIZE[0] - slide);
        for (op, want) in [
            (BoolOperation::Union, 2.0 * whole - common),
            (BoolOperation::Intersection, common),
            (BoolOperation::Subtraction, whole - common),
        ] {
            match boolean(op, a.clone(), b.clone()) {
                Ok(body) => {
                    let got = if body.faces.is_empty() {
                        0.0
                    } else {
                        body_volume(&body).expect("volume")
                    };
                    if (got - want).abs() > 1e-6 {
                        wrong.push(format!("{op:?} slid {slide}: {got}, not {want}"));
                    }
                }
                Err(BoolError::RelationUndecided { .. }) => {}
                Err(e) => println!("{op:?} slid {slide}: {e}"),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same copies through the N-body boolean.
#[test]
fn a_slid_copy_among_many_bodies_is_served_right_or_declined() {
    use popkern_bool::{BoolOptions, SetExpr, nary_boolean};
    let a = rounded_box();
    let whole = rounded_volume(SIZE[0]);
    let mut wrong = Vec::new();
    for slide in [0.05, 0.31, 0.6157, 0.9, 1.3] {
        let b = a
            .transform(&Transform3::translation(slide, 0.0, 0.0))
            .expect("slid copy");
        let common = rounded_volume(SIZE[0] - slide);
        let (x, y) = (SetExpr::body(0), SetExpr::body(1));
        for (name, expr, want) in [
            ("union", x.clone().or(y.clone()), 2.0 * whole - common),
            ("common", x.clone().and(y.clone()), common),
            ("cut", x.minus(y), whole - common),
        ] {
            match nary_boolean(&[&a, &b], &expr, &BoolOptions::default()) {
                Ok(body) if body.faces.is_empty() => {
                    wrong.push(format!("{name} slid {slide}: empty, not {want}"));
                }
                Ok(body) => {
                    let got = body_volume(&body).expect("volume");
                    if (got - want).abs() > 1e-6 {
                        wrong.push(format!("{name} slid {slide}: {got}, not {want}"));
                    }
                }
                Err(e) => println!("{name} slid {slide}: {e}"),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
