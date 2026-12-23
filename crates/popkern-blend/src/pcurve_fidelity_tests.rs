//! Validation of the pcurve-fidelity instrument.
//!
//! An instrument that has only been run on the thing it is
//! investigating is not evidence. These pin a known-good reading and a
//! known-bad one, plus the orientation trap that produced a retracted
//! root cause during the PnS campaign.

use super::*;

fn cube() -> BRep {
    BRep::unit_cube().expect("unit cube fixture")
}

fn all_faces(brep: &BRep) -> Vec<FaceHandle> {
    brep.faces.iter().map(|(f, _)| f).collect()
}

/// KNOWN GOOD: a unit cube's pcurves are exact, so the instrument must
/// read essentially zero. If this ever drifts, the instrument is lying
/// about everything else it reports.
#[test]
fn a_clean_body_reads_near_zero() {
    let brep = cube();
    let fidelity =
        measure_pcurve_fidelity(&brep, &all_faces(&brep)).expect("a cube has measurable pcurves");
    assert!(
        fidelity.measured >= 12,
        "a cube should measure at least a dozen half-edges, got {}",
        fidelity.measured
    );
    assert!(
        fidelity.worst < 1e-9,
        "a clean body must read near zero, got {:.3e} on {:?}",
        fidelity.worst,
        fidelity.worst_edge
    );
}

/// KNOWN BAD: displace one pcurve and the instrument must find it, and
/// find it on the face that was damaged. Without this the "near zero"
/// result above could equally mean the instrument measures nothing.
#[test]
fn a_damaged_pcurve_is_found_and_located() {
    let mut brep = cube();
    let (face, half_edge) = brep
        .faces
        .iter()
        .find_map(|(f, d)| {
            let loop_data = brep.loops.get(d.outer_loop)?;
            Some((f, loop_data.half_edge))
        })
        .expect("cube has a face with a loop");
    let displaced = {
        use popkern_core::geometry::pcurve::{Pcurve, PcurveGeometry};
        let pc = brep.half_edges[half_edge]
            .pcurve
            .as_ref()
            .expect("cube half-edge has a pcurve")
            .clone();
        // Replace it with a straight segment between its own endpoints
        // slid 0.25 in u. Variant-agnostic on purpose: the point is to
        // put the pcurve somewhere it demonstrably is not supposed to
        // be, whatever form it started in.
        let a = pc.point_at(pc.t_start);
        let b = pc.point_at(pc.t_end);
        Pcurve {
            geometry: PcurveGeometry::Linear {
                start: (a.x + 0.25, a.y),
                end: (b.x + 0.25, b.y),
            },
            t_start: pc.t_start,
            t_end: pc.t_end,
        }
    };
    brep.half_edges[half_edge].pcurve = Some(displaced);

    let fidelity =
        measure_pcurve_fidelity(&brep, &all_faces(&brep)).expect("damaged body still measures");
    assert!(
        fidelity.worst > 1e-3,
        "a displaced pcurve must be detected, got {:.3e}",
        fidelity.worst
    );
    assert_eq!(
        fidelity.worst_face, face,
        "the instrument must point at the face that was damaged"
    );
}

/// THE ORIENTATION TRAP. Reversing a pcurve's control points leaves it
/// tracing the same curve backwards — geometrically identical, and it
/// must still read near zero. A probe that samples both sides forward
/// reads this as ~0.9 * chord and reports a defect that is not there;
/// that error produced a retracted root cause (PK-202).
#[test]
fn a_reversed_pcurve_is_not_a_defect() {
    let mut brep = cube();
    let half_edge = brep
        .faces
        .iter()
        .find_map(|(_, d)| Some(brep.loops.get(d.outer_loop)?.half_edge))
        .expect("cube has a face with a loop");
    let reversed = {
        use popkern_core::geometry::pcurve::{Pcurve, PcurveGeometry};
        let pc = brep.half_edges[half_edge]
            .pcurve
            .as_ref()
            .expect("pcurve present")
            .clone();
        // Rebuild the same UV segment traversed the other way —
        // geometrically identical, parametrically reversed. Built from
        // the original's own endpoints so it is a true reversal
        // whatever variant the original was.
        let a = pc.point_at(pc.t_start);
        let b = pc.point_at(pc.t_end);
        Pcurve {
            geometry: PcurveGeometry::Linear {
                start: (b.x, b.y),
                end: (a.x, a.y),
            },
            t_start: pc.t_start,
            t_end: pc.t_end,
        }
    };
    brep.half_edges[half_edge].pcurve = Some(reversed);

    let fidelity =
        measure_pcurve_fidelity(&brep, &all_faces(&brep)).expect("reversed body still measures");
    assert!(
        fidelity.worst < 1e-9,
        "a REVERSED pcurve traces the same curve and must not read as a defect; \
         got {:.3e}. This is the exact error that produced a retracted root cause.",
        fidelity.worst
    );
}

/// No faces means no measurement — never a zero, which would read as
/// a pass.
#[test]
fn nothing_measurable_returns_none() {
    let brep = cube();
    assert!(measure_pcurve_fidelity(&brep, &[]).is_none());
}

/// The rim/spoke split must partition exactly what the unfiltered
/// instrument measures: same half-edge count, same worst reading, and
/// the shared edge between two "cap" faces classified as spoke on both
/// sides. A split that dropped or double-counted half-edges could
/// attribute a deviation to the wrong family — which is the exact
/// failure this instrument exists to prevent.
#[test]
fn rim_spoke_split_partitions_the_unfiltered_measurement() {
    let brep = cube();
    // Two adjacent cube faces stand in for a two-sector cap: their
    // shared edge is the "spoke", every other loop edge is "rim".
    let (face_a, face_b) = brep
        .edges
        .iter()
        .find_map(|(_, e)| {
            let ha = brep.half_edges.get(e.half_edge)?;
            let hb = ha.mate().and_then(|m| brep.half_edges.get(m))?;
            let fa = brep.loops.get(ha.loop_)?.face;
            let fb = brep.loops.get(hb.loop_)?.face;
            (fa != fb).then_some((fa, fb))
        })
        .expect("cube has an edge between two distinct faces");
    let caps = [face_a, face_b];

    let whole = measure_pcurve_fidelity(&brep, &caps).expect("two cube faces measure");
    let split = measure_cap_boundary_fidelity_split(&brep, &caps);
    let rim = split.rim.expect("two adjacent faces have rim edges");
    let spoke = split.spoke.expect("two adjacent faces share a spoke edge");

    assert_eq!(
        rim.measured + spoke.measured,
        whole.measured,
        "the split must partition the unfiltered measurement, not resample it"
    );
    assert_eq!(
        spoke.measured, 2,
        "exactly the two half-edges of the shared edge are spokes"
    );
    let split_worst = rim.worst.max(spoke.worst);
    assert!(
        (split_worst - whole.worst).abs() < 1e-15,
        "the families' worst must reproduce the unfiltered worst: \
         rim={:.3e} spoke={:.3e} whole={:.3e}",
        rim.worst,
        spoke.worst,
        whole.worst
    );
}

/// A pcurve that traces the right curve at a different RATE must show
/// a large same-fraction error and a small nearest-point one.
///
/// Without this distinction the two failure modes are indistinguishable,
/// and they call for opposite repairs: re-derive the pcurve, versus
/// re-parameterise it (or compare by nearest point). Squaring the
/// parameterisation of a good pcurve is the cleanest way to produce
/// one without producing the other.
#[test]
fn a_reparameterised_pcurve_separates_the_two_measures() {
    use popkern_core::geometry::pcurve::{Pcurve, PcurveGeometry};
    let mut brep = cube();
    let half_edge = brep
        .faces
        .iter()
        .find_map(|(_, d)| Some(brep.loops.get(d.outer_loop)?.half_edge))
        .expect("cube has a face with a loop");
    let squashed = {
        let pc = brep.half_edges[half_edge]
            .pcurve
            .as_ref()
            .expect("pcurve present")
            .clone();
        let a = pc.point_at(pc.t_start);
        let b = pc.point_at(pc.t_end);
        // Same segment, but only the first half of it is traversed
        // over the full parameter range: the image still lies ON the
        // edge curve, just at the wrong rate.
        Pcurve {
            geometry: PcurveGeometry::Linear {
                start: (a.x, a.y),
                end: (0.5 * (a.x + b.x), 0.5 * (a.y + b.y)),
            },
            t_start: pc.t_start,
            t_end: pc.t_end,
        }
    };
    brep.half_edges[half_edge].pcurve = Some(squashed);

    let f = measure_pcurve_fidelity(&brep, &all_faces(&brep)).expect("measurable");
    assert!(
        f.worst > 1e-3,
        "a rate mismatch must show up in the same-fraction measure, got {:.3e}",
        f.worst
    );
    assert!(
        f.worst_nearest_point < f.worst * 0.5,
        "…and must NOT show up nearly as strongly in nearest-point: \
         same_fraction={:.3e} nearest={:.3e}",
        f.worst,
        f.worst_nearest_point
    );
}

/// A closed rim's two ends are one point: read by them, the fin running
/// back measured a diameter off on a plain cylinder (PK-1424).
#[test]
fn a_cylinders_closed_rims_read_near_zero() {
    let cylinder = BRep::cylinder(1.0, 2.0).unwrap();
    let fidelity = measure_pcurve_fidelity(&cylinder, &all_faces(&cylinder)).unwrap();
    assert!(fidelity.worst < 5e-2, "{fidelity:?}");
}
