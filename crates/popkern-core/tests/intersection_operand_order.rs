//! Operand-order equivalence of the surface-surface intersection
//! solver on the measured grazing fillet pair.
//!
//! The fixture is the cylinder strip × NURBS cap sector from a served
//! mixed-radius pyramid corner (captured 2026-08-08), the pair whose
//! crossing the solver historically found cylinder-first and lost
//! free-form-first: the seed Newton anchored its advancing plane on
//! operand 1 only, tangent-classified seeds were dropped when no
//! coincident region covered them, and a seed converging slightly
//! outside a non-periodic window terminated the march at its first
//! step. All three are fixed (dual-anchor seeding, angular-floor
//! tangent demotion, non-periodic march-window entry band); this pin
//! holds the solver to order-equivalent results on the real geometry.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::intersection::SurfaceSurfaceIntersectionResult;
use popkern_core::geometry::intersection::degeneracy::DefaultDegeneracyHandler;
use popkern_core::geometry::intersection::{
    SurfaceSurfaceIntersection, intersect_surfaces_with_handler,
};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;

struct TrimmedSurface {
    geometry: SurfaceGeometry,
    u_range: (f64, f64),
    v_range: (f64, f64),
}

fn load_pair() -> (TrimmedSurface, TrimmedSurface) {
    let raw = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/grazing_strip_cap_pair.json"
    ))
    .expect("read grazing pair fixture");
    let v: serde_json::Value = serde_json::from_str(&raw).expect("parse fixture");
    let cyl: SurfaceGeometry = serde_json::from_value(v["cylinder"].clone()).expect("cylinder");
    let ff: SurfaceGeometry = serde_json::from_value(v["free_form"].clone()).expect("free_form");
    let range = |key: &str| -> (f64, f64) {
        (
            v[key][0].as_f64().expect("range lo"),
            v[key][1].as_f64().expect("range hi"),
        )
    };
    (
        TrimmedSurface {
            geometry: cyl,
            u_range: range("cylinder_u"),
            v_range: range("cylinder_v"),
        },
        TrimmedSurface {
            geometry: ff,
            u_range: range("free_form_u"),
            v_range: range("free_form_v"),
        },
    )
}

#[test]
fn grazing_strip_cap_pair_intersects_equivalently_in_both_operand_orders() {
    let (cyl, ff) = load_pair();
    let (cu, cv) = (cyl.u_range, cyl.v_range);
    let (fu, fv) = (ff.u_range, ff.v_range);
    let (cyl, ff) = (cyl.geometry, ff.geometry);
    // The self-intersection validator's coarse tolerance: 2× linear.
    let tol = Tolerance::default();
    let coarse = Tolerance::default()
        .with_linear(tol.linear() * 2.0)
        .with_angular(tol.angular())
        .with_parametric(tol.parametric_base());

    let analytic_first = intersect_surfaces_with_handler(
        &cyl,
        cu,
        cv,
        &ff,
        fu,
        fv,
        &coarse,
        &DefaultDegeneracyHandler,
    )
    .expect("analytic-first intersect");
    let free_form_first = intersect_surfaces_with_handler(
        &ff,
        fu,
        fv,
        &cyl,
        cu,
        cv,
        &coarse,
        &DefaultDegeneracyHandler,
    )
    .expect("free-form-first intersect");

    // Every curve lies where the caller asked: over its whole length inside
    // both windows, to a millionth of their widths.
    let inside = |(u, v): (f64, f64), ur: (f64, f64), vr: (f64, f64)| {
        let within = |x: f64, (lo, hi): (f64, f64)| {
            let slack = 1e-6 * (hi - lo);
            x >= lo - slack && x <= hi + slack
        };
        within(u, ur) && within(v, vr)
    };
    let curves = |r: &SurfaceSurfaceIntersectionResult, cyl_first: bool| {
        for hit in &r.intersections {
            let SurfaceSurfaceIntersection::Curve(c) = hit else {
                continue;
            };
            let (on_cyl, on_cap) = match cyl_first {
                true => (&c.curve_uv1, &c.curve_uv2),
                false => (&c.curve_uv2, &c.curve_uv1),
            };
            let (t0, t1) = c.curve_3d.parameter_range();
            for k in 0..=8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (p, q) = (on_cyl.point_at(t), on_cap.point_at(t));
                assert!(
                    inside((p.x, p.y), cu, cv) && inside((q.x, q.y), fu, fv),
                    "a curve outside the windows: strip ({}, {}), cap ({}, {})",
                    p.x,
                    p.y,
                    q.x,
                    q.y
                );
            }
        }
        r.intersections.len()
    };
    assert_eq!(
        curves(&analytic_first, true),
        curves(&free_form_first, false),
        "operand order must not change the intersection set"
    );
}
