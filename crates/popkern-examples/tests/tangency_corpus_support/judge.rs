//! The tangency corpus's judge: one boolean run against its case's
//! closed form for its policy (a served body validated and measured, a
//! decline naming exactly its contacts, an empty result empty), shared
//! by the corpus table and the mechanisms' negative controls.

use popkern_bool::{BoolError, BoolOptions, boolean_with_options};
use popkern_core::geometry::Point3;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;

use super::Expect;

/// Relative volume and area error a served body may carry.
pub const MEASURE_REL: f64 = 1e-6;

/// One run's verdict: `Ok(worst relative measure error)` or why it failed.
pub fn judge(
    outcome: &Result<BRep, BoolError>,
    expect: &Expect,
    glued: &[Point3],
    place: &popkern_core::geometry::Transform3,
    scale: f64,
    tol: &Tolerance,
) -> Result<f64, String> {
    let near = |p: &Point3, q: &Point3| p.distance_to(q) <= 1e-5 * scale.max(1.0);
    match (outcome, expect) {
        (Ok(body), Expect::Body { volume, area }) => {
            if body.faces.is_empty() {
                return Err("served an empty body".into());
            }
            let issues = body.validate_all();
            if let Some(first) = issues.first() {
                return Err(format!("validate_all: {first}"));
            }
            // A general body holds each contact as topology: pieces
            // touching unglued validate and measure the same.
            let held = body.contacts();
            let unglued: Vec<Point3> = glued
                .iter()
                .map(|p| place.apply_point(p))
                .filter(|w| !held.iter().any(|c| near(&c.location, w)))
                .collect();
            if !unglued.is_empty() {
                return Err(format!("contacts not glued: {unglued:?}"));
            }
            let measured = body;
            let v =
                popkern_measure::body_volume(measured, tol).map_err(|e| format!("volume: {e}"))?;
            let a = popkern_measure::body_surface_area(measured, tol)
                .map_err(|e| format!("area: {e}"))?;
            let (want_v, want_a) = (volume * scale.powi(3), area * scale * scale);
            let (ev, ea) = ((v - want_v).abs() / want_v, (a - want_a).abs() / want_a);
            // The boundary is known to the tolerance, so the volume is
            // known to about tolerance × area beyond the measure's own
            // precision (a pole cap 1e-4 high: 4%).
            let bound_v = MEASURE_REL * want_v + tol.linear() * want_a;
            // And the area to about tolerance × perimeter (a square's
            // for that area).
            let bound_a = MEASURE_REL * want_a + 4.0 * tol.linear() * want_a.sqrt();
            if (v - want_v).abs() > bound_v || (a - want_a).abs() > bound_a {
                return Err(format!(
                    "volume {v} (want {want_v}, rel {ev:.1e}; mesh reads {}), area {a} (want {want_a}, rel {ea:.1e})",
                    mesh_volume(measured).map_or("?".into(), |m| format!("{m}"))
                ));
            }
            Ok(ev.max(ea))
        }
        (Ok(body), Expect::Empty) if body.faces.is_empty() => Ok(0.0),
        (Err(BoolError::NonManifoldResult { contacts }), Expect::NonManifold(at)) => {
            let want: Vec<Point3> = at.iter().map(|p| place.apply_point(p)).collect();
            let missing: Vec<_> = want
                .iter()
                .filter(|w| !contacts.iter().any(|c| near(&c.location, w)))
                .collect();
            let extra: Vec<_> = contacts
                .iter()
                .filter(|c| !want.iter().any(|w| near(&c.location, w)))
                .map(|c| c.location)
                .collect();
            if missing.is_empty() && extra.is_empty() {
                Ok(0.0)
            } else {
                Err(format!(
                    "contacts: missing {missing:?}, unexpected {extra:?}"
                ))
            }
        }
        (Ok(body), e) => Err(format!(
            "served V{} E{} F{}, expected {e:?}",
            body.vertices.len(),
            body.edges.len(),
            body.faces.len()
        )),
        (Err(err), e) => Err(format!("declined `{err}`, expected {e:?}")),
    }
}

/// Seconds a run may take before it counts as failed: a hang, not a
/// slow run (a kilometre-scale run under full-suite load took over 60).
pub const RUN_LIMIT_S: u64 = 300;

/// One boolean and its verdict, in a thread with a deadline: a run that
/// does not finish fails its row (the thread is left to the process's
/// end), so one stuck case cannot hide the rest of the table.
#[allow(clippy::too_many_arguments)]
pub fn run_with_watchdog(
    op: popkern_bool::BoolOperation,
    a: BRep,
    b: BRep,
    tol: Tolerance,
    options: BoolOptions,
    (expect, glued): (Expect, Vec<Point3>),
    place: popkern_core::geometry::Transform3,
    scale: f64,
) -> Result<f64, String> {
    let (send, receive) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let outcome = boolean_with_options(op, a, b, tol, None, &options);
        let _ = send.send(judge(&outcome, &expect, &glued, &place, scale, &tol));
    });
    receive
        .recv_timeout(std::time::Duration::from_secs(RUN_LIMIT_S))
        .unwrap_or_else(|_| Err(format!("did not finish in {RUN_LIMIT_S} s")))
}

/// The volume of a fine tessellation, independent of the measure's
/// quadrature: a disagreement attributes a wrong volume to the measure,
/// an agreement to the body.
pub fn mesh_volume(body: &BRep) -> Option<f64> {
    // A chord of 1e-4 of the body's size: fine enough to attribute a
    // wrong volume (the chord's error is under 1e-7 of it), coarse
    // enough to stay a fraction of a second.
    let size = popkern_measure::body_bounding_box(body)
        .map(|b| b.min.distance_to(&b.max))
        .unwrap_or(1.0);
    let options = popkern_mesh::TessellationOptions {
        chord_height: 1e-4 * size.max(1e-9),
        ..Default::default()
    };
    let mesh = popkern_mesh::tessellate(body, &options).ok()?;
    let p = |i: usize| mesh.vertices[i].position;
    Some(
        mesh.triangles
            .iter()
            .map(|t| {
                let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
                (a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                    + a.z * (b.x * c.y - b.y * c.x))
                    / 6.0
            })
            .sum::<f64>()
            .abs(),
    )
}
