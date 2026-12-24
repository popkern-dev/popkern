//! What a STEP file written with fewer digits does to a setback cap's
//! curvature continuity (PK-915).
//!
//! OpenCASCADE writes reals to 12 significant digits, popkern 16. The
//! export's conditioned corner block amplifies a change in a coordinate
//! into one in curvature close to the cap's corners, so a reader that
//! writes few digits can move a seam past its gate. Rounding popkern's
//! own export reproduces OpenCASCADE's readings on every seam, which
//! keeps the measurement here without the OCC venv.
//!
//! Each seam is held to its own gate, the relative one times the bending
//! beside it, as `step_roundtrip_continuity` holds it. Against the
//! unscaled gate three of the saddle's seams read as dropping at any
//! precision. See docs/decisions/
//! 2026-09-26-interchange-continuity-at-setback-corners.md.

use popkern_blend::ContinuityGates;
use popkern_blend::blend_continuity_certification::evidence_certify_options;
use popkern_core::geometry::Point3;
use popkern_core::geometry::certify::{SeamCertificate, SeamCertifyOptions};
use popkern_core::geometry::curve::CurveEval;
use popkern_core::topology::edge_seam_certificate::certify_edge_seam;
use popkern_core::topology::{BRep, EdgeHandle};

#[path = "step_roundtrip_continuity_support/kp_caps.rs"]
#[allow(dead_code)]
mod kp_caps;

#[path = "step_roundtrip_continuity_support/seam_gates.rs"]
mod seam_gates;
use seam_gates::seam_gates;

/// Every real in the DATA section rewritten to `digits` significant
/// digits, as a reader that writes fewer digits would.
fn round_reals(step: &str, digits: usize) -> String {
    let Some(start) = step.find("DATA;") else {
        return step.to_string();
    };
    let (head, data) = step.split_at(start);
    let bytes = data.as_bytes();
    let mut out = String::with_capacity(data.len());
    let mut i = 0;
    let numeric =
        |c: u8| c.is_ascii_digit() || c == b'.' || c == b'E' || c == b'e' || c == b'-' || c == b'+';
    while i < bytes.len() {
        let c = bytes[i];
        let prev = if i == 0 { b' ' } else { bytes[i - 1] };
        let starts = (c.is_ascii_digit() || c == b'-' || c == b'.')
            && !(prev.is_ascii_alphanumeric() || prev == b'#' || prev == b'_' || prev == b'.');
        if starts {
            let mut j = i + 1;
            while j < bytes.len() && numeric(bytes[j]) {
                j += 1;
            }
            let token = &data[i..j];
            if token.contains('.')
                && let Ok(x) = token.parse::<f64>()
            {
                out.push_str(&format!("{:.*E}", digits - 1, x));
            } else {
                out.push_str(token);
            }
            i = j;
        } else {
            out.push(c as char);
            i += 1;
        }
    }
    format!("{head}{out}")
}

fn export(brep: &BRep) -> String {
    let doc = popkern_io::StepDocument {
        products: vec![popkern_io::StepProductNode {
            name: "saddle".into(),
            id: "SADDLE".into(),
            children: vec![],
            shapes: vec![std::sync::Arc::new(popkern_io::ShapeRep {
                kind: popkern_io::ShapeRepKind::AdvancedBrep,
                solids: vec![brep.clone()],
                context: popkern_io::RepresentationContext::default(),
                non_brep_items: vec![],
            })],
            metadata: popkern_io::ProductMetadata::default(),
        }],
        roots: vec![0],
        units: popkern_io::UnitContext::default(),
        opaque_bag: popkern_io::OpaqueBag::default(),
    };
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("step_twelve_digit_corner");
    std::fs::create_dir_all(&dir).expect("dir");
    let path = dir.join("saddle.step");
    popkern_io::export_step_file(&doc, &path, &popkern_io::StepExportOptions::default())
        .expect("export");
    std::fs::read_to_string(&path).expect("read back")
}

fn import(text: &str) -> Vec<BRep> {
    let result =
        popkern_io::import_step(text.as_bytes(), &popkern_io::StepImportOptions::default())
            .expect("import");
    result
        .document
        .products
        .into_iter()
        .flat_map(|p| p.shapes)
        .flat_map(|s| s.solids.clone())
        .collect()
}

/// The seam of `bodies` with `edge`'s endpoints and midpoint.
fn matched(
    brep: &BRep,
    edge: EdgeHandle,
    bodies: &[BRep],
    tol: f64,
) -> Option<(usize, EdgeHandle)> {
    let ends = |b: &BRep, e: EdgeHandle| -> Option<([Point3; 2], Point3)> {
        let d = b.edges.get(e)?;
        let c = d.curve.as_ref()?;
        let h = b.half_edges.get(d.half_edge)?;
        let t = h.mate().and_then(|m| b.half_edges.get(m))?;
        Some((
            [
                b.vertices.get(h.origin)?.position,
                b.vertices.get(t.origin)?.position,
            ],
            c.geometry.point_at(0.5 * (c.t_start + c.t_end)),
        ))
    };
    let (key, mid) = ends(brep, edge)?;
    let near = |a: &Point3, b: &Point3| a.distance_to(b) <= tol;
    bodies.iter().enumerate().find_map(|(i, b)| {
        b.edges
            .keys()
            .find(|&e| {
                ends(b, e).is_some_and(|(k, m)| {
                    ((near(&key[0], &k[0]) && near(&key[1], &k[1]))
                        || (near(&key[0], &k[1]) && near(&key[1], &k[0])))
                        && near(&mid, &m)
                })
            })
            .map(|e| (i, e))
    })
}

/// What a file written at `digits` significant digits does to the seams
/// of `body` that are certified G2 in it.
struct Crossing {
    /// The seams certified G2 natively.
    held: usize,
    /// Those not certified G2 from the full-precision file.
    dropped: usize,
    /// Those certified from the full-precision file and not from the
    /// rounded one, with its certificate and gate; `None` where the
    /// rounded file has no such seam.
    rounded_only: Vec<Option<(SeamCertificate, f64)>>,
}

fn crossing(body: &BRep, digits: usize) -> Crossing {
    let commercial = ContinuityGates::commercial();
    // Each seam against its own bending, as the round trip audits it.
    let read = |b: &BRep, e: EdgeHandle| {
        let gates = seam_gates(b, e, &commercial);
        let options = SeamCertifyOptions {
            budget: 4096,
            ..evidence_certify_options(b, &gates)
        };
        (certify_edge_seam(b, e, &options), gates.g2_curvature)
    };
    let holds = |(c, gate): &(SeamCertificate, f64)| c.bounds_cover_seam() && c.g2_upper <= *gate;
    let text = export(body);
    let full = import(&text);
    let rounded = import(&round_reals(&text, digits));
    let from = |bodies: &[BRep], edge| {
        matched(body, edge, bodies, commercial.g0_gap).map(|(i, e)| read(&bodies[i], e))
    };
    let mut out = Crossing {
        held: 0,
        dropped: 0,
        rounded_only: Vec::new(),
    };
    for edge in body.edges.keys() {
        if !holds(&read(body, edge)) {
            continue;
        }
        out.held += 1;
        let Some(f) = from(&full, edge) else {
            panic!("native G2 seam {edge:?} unmatched after import");
        };
        if !holds(&f) {
            out.dropped += 1;
            continue;
        }
        let r = from(&rounded, edge);
        if !r.as_ref().is_some_and(holds) {
            out.rounded_only.push(r);
        }
    }
    out
}

/// OpenCASCADE's 12 digits are enough: every seam certified G2 natively
/// is certified G2 from the rounded file too, on both caps.
#[test]
fn twelve_digits_keep_every_cap_seam() {
    for (name, body, held) in [
        ("saddle", kp_caps::notched_saddle(), 24),
        ("pyramid apex", kp_caps::pyramid_apex(), 60),
    ] {
        let body = body.unwrap_or_else(|e| panic!("{name}: {e}"));
        let at = crossing(&body, 12);
        assert_eq!((at.held, at.dropped), (held, 0), "{name}");
        assert_eq!(at.rounded_only.len(), 0, "{name}: {:?}", at.rounded_only);
    }
}

/// The control: two digits fewer drop seams of each cap, and the drops
/// are real, a point of the seam certified past its gate, not a loose
/// bound.
#[test]
fn ten_digits_break_the_corner_seams() {
    for (name, body) in [
        ("saddle", kp_caps::notched_saddle()),
        ("pyramid apex", kp_caps::pyramid_apex()),
    ] {
        let body = body.unwrap_or_else(|e| panic!("{name}: {e}"));
        let dropped = crossing(&body, 10).rounded_only;
        assert!(dropped.len() >= 6, "{name}: {dropped:?}");
        for seam in dropped {
            let Some((certificate, gate)) = seam else {
                panic!("{name}: a seam is unmatched in the rounded file");
            };
            assert!(
                certificate.certified_above(2, gate).is_some(),
                "{name}: {certificate:?} against {gate}"
            );
        }
    }
}
