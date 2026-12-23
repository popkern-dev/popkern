use super::*;
use crate::topology::{BrepFaceUseTrimAuthorityFindingKind, analyze_brep_face_use_trim_authority};

fn options() -> BrepFaceUseTrimAuthorityOptions {
    BrepFaceUseTrimAuthorityOptions {
        tolerance: 1e-6,
        samples: 9,
    }
}

#[test]
fn repair_materializes_explicit_authority_for_reused_loop_on_same_surface() {
    let mut brep = BRep::unit_cube().unwrap();
    let faces = brep.faces.keys().take(2).collect::<Vec<_>>();
    let source_loop = brep.faces[faces[0]].outer_loop;
    brep.faces[faces[1]].outer_loop = source_loop;
    brep.faces[faces[1]].surface = brep.faces[faces[0]].surface.clone();

    let before = analyze_brep_face_use_trim_authority(&brep, options());
    assert!(before.findings.iter().any(|finding| {
        finding.kind == BrepFaceUseTrimAuthorityFindingKind::LoopOwnershipMismatch
    }));

    let repaired = repair_brep_face_use_trim_authority_transactionally(&brep, options())
        .expect("same-surface loop reuse should be materializable as face-use authority");

    assert!(
        repaired.report.after.is_clean(),
        "{:#?}",
        repaired.report.after
    );
    assert!(repaired.report.materialized_face_uses > 0);
    assert_eq!(
        repaired.report.after.explicit_face_use_authorities,
        repaired.report.materialized_face_uses
    );
    assert!(
        analyze_brep_face_use_trim_authority(&brep, options()).loop_ownership_mismatches > 0,
        "transaction must not mutate the input BRep"
    );
}

#[test]
fn repair_declines_when_face_surface_cannot_support_loop_vertices() {
    let mut brep = BRep::unit_cube().unwrap();
    let faces = brep.faces.keys().take(2).collect::<Vec<_>>();
    brep.faces[faces[1]].outer_loop = brep.faces[faces[0]].outer_loop;

    let failure = repair_brep_face_use_trim_authority_transactionally(&brep, options())
        .expect_err("different-surface loop reuse must not be silently accepted");

    assert!(failure.report.before.loop_ownership_mismatches > 0);
    assert!(failure.report.after.has_blocking_findings());
}

/// The pcurve synthesized for each fin of a cylinder's closed rims runs its fin's own way, not the other's
/// (PK-1424; the ends of a closed curve were compared, which tie, so
/// the rim's second fin got its pcurve backwards and the gap check,
/// asking the same question, passed it).
#[test]
fn a_rims_synthesized_pcurve_runs_its_own_fins_way() {
    use crate::geometry::SurfaceEval;
    let cylinder = BRep::cylinder(1.0, 2.0).unwrap();
    let loose = BrepFaceUseTrimAuthorityOptions {
        tolerance: 1e-3,
        ..options()
    };
    let mut rims = 0;
    for (fin, data) in &cylinder.half_edges {
        if cylinder.fin_end(fin) != Some(data.origin) {
            continue;
        }
        rims += 1;
        let face = cylinder.loops[data.loop_].face;
        let surface = &cylinder.faces[face].surface.as_ref().unwrap().geometry;
        let quarter = |p: &Pcurve| {
            let (a, b) = p.parameter_range();
            let uv = p.point_at(a + 0.25 * (b - a));
            surface.point_at(uv.x, uv.y)
        };
        let stored = quarter(data.pcurve.as_ref().unwrap());
        let made = synthesize_face_use_pcurve(&cylinder, face, fin, loose).expect("synthesized");
        let made = quarter(&made);
        assert!(
            made.distance_to(&stored) < 1e-3,
            "{fin:?}: a quarter along at {made:?}, its pcurve at {stored:?}"
        );
    }
    assert_eq!(rims, 4);
}
