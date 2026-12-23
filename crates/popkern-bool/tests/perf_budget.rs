//! Boolean CI performance budget gate (PK-272).
//!
//! Absolute wall-clock budgets for end-to-end boolean operations, in
//! the PK-190 pattern (`popkern-blend/tests/perf_budget.rs`): each
//! budget is `measured × 5 headroom`, measured as best-of-5 release
//! wall clock on the dev reference machine (16-core linux). A
//! regression past a budget fails the build. Budgets are meaningless
//! in debug builds — every test self-skips outside release. CI runs
//! this file in the release-mode `perf` job; locally use
//! `tools/quality-check.sh --perf`.
//!
//! # Why these cases
//!
//! Before PK-272, boolean end-to-end performance was entirely
//! unmeasured, and every boolean ran an unconditional `validate_all()`
//! (O(n²) surface-surface self-intersection sweep) purely to print a
//! stderr diagnostic — ungated in release. The real correctness gate
//! is `validate::post_check` (which runs either way); the diagnostic
//! is now debug/the `boolean` trace topic-only. The cases below cover the cost
//! regimes that change decision:
//!
//! - **box-box** — minimal all-planar op: pipeline overhead floor.
//! - **~100-face prism** — face-count scaling on all-planar input.
//! - **filleted-operand** — operand carrying fillet strips and corner
//!   patches (cylinder/sphere/NURBS), the normal CAD workflow and the
//!   regime where the ungated `validate_all` cost the most (~1/3 of
//!   the op at bench scale).
//! - **torus-carrying** — operand with a periodic torus fillet strip,
//!   the slowest surface class in the self-intersection sweep (no
//!   analytic torus SSI arm — PK-279).
//!
//! # Before/after at the same sites (PK-272 acceptance row 403)
//!
//! Best-of-5 release wall clock, single-threaded, 2026-08-14 dev
//! reference machine, before → after gating the `validate_all` stderr
//! diagnostic and the compute-and-discard sliver/watertightness
//! diagnostics:
//!
//! | case | before | after |
//! |---|---|---|
//! | box-box union | 9.55 ms | 9.49 ms |
//! | ~100-face prism union | 29.54 ms | 27.91 ms |
//! | filleted-cube pocket subtraction | 26.10 ms | 17.65 ms |
//! | torus-carrying cylinder union | 25.38 ms | 24.24 ms |
//!
//! The scope's "possibly 10–100× on filleted operands" hypothesis was
//! REFUTED at these operand sizes: the largest win is 32% (filleted
//! cube, ~30 curved faces). The sweep is O(n²) in face count, so the
//! gate matters more as parts grow, but at bench scale the boolean
//! pipeline itself dominates.

use popkern_blend::{FilletOptions, FilletRadius, FilletSpec, fillet_edges};
use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use std::time::{Duration, Instant};

/// The size these parts are built at, in metres per drawn unit: a unit
/// cube is a centimetre. At the kernel's fixed resolution a part a metre
/// across asks a hundred times an everyday part's relative accuracy, and
/// its time measures that (PK-1423); every baseline here was taken at a
/// million resolutions to the unit, as a centimetre is.
const PART: f64 = 0.01;

/// `body`, drawn in units, at [`PART`].
fn sized(body: BRep) -> BRep {
    at(body, PART)
}

/// The slotted disc's size: a drawn unit is a metre. Its gate is a ratio
/// tuned on tight solver windows: a face under half a metre takes
/// headroom of twice its size (`uv_projection_padding`), so a small
/// disc's slot records run on past its rim and the late cut reads 1.88
/// to 2.04 where this size reads 1.74 to 1.81 (PK-1442).
const DISC: f64 = 1.0;

/// `body` at `size` metres per drawn unit.
fn at(body: BRep, size: f64) -> BRep {
    body.transform(&Transform3::scale_uniform(size))
        .expect("a similarity")
}

fn tol() -> Tolerance {
    Tolerance::default()
}

/// Skip guard: budgets only bind in release builds.
fn debug_skip(name: &str) -> bool {
    if cfg!(debug_assertions) {
        eprintln!(
            "PK-272 perf budget [{name}]: skipped in debug — enforced by the CI release perf job"
        );
        return true;
    }
    false
}

/// Best-of-N wall clock for `op`, with one warmup call.
fn best_of<F: FnMut()>(n: usize, mut op: F) -> Duration {
    op();
    let mut best = Duration::MAX;
    for _ in 0..n {
        let t0 = Instant::now();
        op();
        best = best.min(t0.elapsed());
    }
    best
}

/// Assert `measured` is within `budget_ms`, printing the number either
/// way so CI logs double as a coarse performance history.
fn assert_budget(name: &str, measured: Duration, budget_ms: u64) {
    let budget = Duration::from_millis(budget_ms);
    eprintln!("PK-272 perf budget [{name}]: best-of-run {measured:?} (budget {budget:?})");
    assert!(
        measured <= budget,
        "PK-272 performance regression: {name} took {measured:?}, budget {budget:?} \
         (= measured baseline × 5 headroom; see file header). A jump past this budget \
         means a fast path stopped applying or an ungated diagnostic sweep returned — \
         check log_validation_issues / log_post_processing_diagnostics gating first."
    );
}

/// Axis-aligned box from `min` to `max` (drawn units) at [`PART`].
fn axis_box(min: Point3, max: Point3) -> BRep {
    let profile = [
        Point3::new(min.x, min.y, min.z),
        Point3::new(max.x, min.y, min.z),
        Point3::new(max.x, max.y, min.z),
        Point3::new(min.x, max.y, min.z),
    ];
    sized(BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), max.z - min.z).expect("axis box builds"))
}

/// Minimal all-planar boolean: two overlapping unit cubes. The
/// pipeline-overhead floor (intersection, split, classify, merge,
/// post-check on ~12 faces).
#[test]
fn box_box_union_within_budget() {
    if debug_skip("box-box union") {
        return;
    }
    let a = sized(BRep::unit_cube().expect("unit cube builds"));
    let b = axis_box(Point3::new(0.5, 0.5, 0.5), Point3::new(1.5, 1.5, 1.5));
    let measured = best_of(5, || {
        let r = popkern_bool::union_ref(&a, &b, None).expect("box-box union succeeds");
        assert!(!r.faces.is_empty(), "union result must be non-empty");
    });
    // Measured 9.49 ms best-of-5 release (2026-08-14) × 5 ≈ 48 ms.
    assert_budget("box-box union", measured, 48);
}

/// Face-count scaling on all-planar input: a 48-gon prism (50 faces)
/// united with a box piercing its side wall — dozens of narrow
/// plane-plane intersections at varied incidence angles.
#[test]
fn many_face_prism_union_within_budget() {
    if debug_skip("~100-face prism union") {
        return;
    }
    let n = 48usize;
    let profile: Vec<Point3> = (0..n)
        .map(|i| {
            let theta = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            Point3::new(theta.cos(), theta.sin(), 0.0)
        })
        .collect();
    let prism =
        sized(BRep::prism(&profile, Vec3::new(0.0, 0.0, 1.0), 1.0).expect("48-gon prism builds"));
    let boss = axis_box(Point3::new(0.5, -0.25, 0.25), Point3::new(1.5, 0.25, 0.75));
    let measured = best_of(5, || {
        let r = popkern_bool::union_ref(&prism, &boss, None).expect("prism-boss union succeeds");
        assert!(
            r.faces.len() > 50,
            "union must keep the prism's facet count (got {})",
            r.faces.len()
        );
    });
    // Measured 27.91 ms best-of-5 release (2026-08-14) × 5 ≈ 140 ms.
    assert_budget("~100-face prism union", measured, 140);
}

/// The normal CAD workflow: boolean on an operand carrying fillet
/// strips. All 12 cube edges filleted (cylinder strips + corner
/// patches), then a pocket subtracted from the top face, clear of the
/// fillets — the cut itself is planar, so this case isolates what the
/// result's curved faces cost in post-op validation.
#[test]
fn filleted_cube_pocket_subtraction_within_budget() {
    if debug_skip("filleted-cube pocket subtraction") {
        return;
    }
    let cube = sized(BRep::unit_cube().expect("unit cube builds"));
    let specs: Vec<FilletSpec> = cube
        .edges
        .keys()
        .map(|e| FilletSpec {
            edge: e,
            radius: FilletRadius::Constant(0.05 * PART),
        })
        .collect();
    let filleted = fillet_edges(&cube, &specs, &FilletOptions::default(), None)
        .expect("12-edge cube fillet succeeds")
        .brep;
    let pocket = axis_box(Point3::new(0.4, 0.4, 0.6), Point3::new(0.6, 0.6, 1.4));
    let measured = best_of(5, || {
        let r = popkern_bool::subtraction_ref(&filleted, &pocket, None)
            .expect("pocket subtraction succeeds");
        assert!(
            r.faces.len() > filleted.faces.len(),
            "subtraction must add pocket walls (got {} faces)",
            r.faces.len()
        );
    });
    // Measured 17.65 ms best-of-5 release (2026-08-14) × 5 ≈ 90 ms.
    // Before PK-272 gating this case measured 26.10 ms — the ungated
    // validate_all diagnostic was ~1/3 of the whole op.
    assert_budget("filleted-cube pocket subtraction", measured, 90);
}

/// Operand carrying a periodic torus fillet strip (cylinder base
/// fillet), united with a box piercing the cylinder wall. Torus faces
/// take the slowest surface-surface path (no analytic torus arm,
/// PK-279); at this face count the sweep cost ~1 ms, but the case
/// pins the slowest surface class so a torus-path regression is
/// caught here first.
#[test]
fn torus_carrying_cylinder_union_within_budget() {
    if debug_skip("torus-carrying cylinder union") {
        return;
    }
    let cyl = sized(BRep::cylinder(1.0, 2.0).expect("cylinder builds"));
    let base_edge = cyl
        .edges
        .keys()
        .find(|&e| {
            let he = cyl.edges[e].half_edge;
            let twin = cyl.half_edges[he].mate().unwrap_or_default();
            let f1 = cyl.loops[cyl.half_edges[he].loop_].face;
            let f2 = cyl.loops[cyl.half_edges[twin].loop_].face;
            if f1 == f2 {
                return false;
            }
            // Base circle: both endpoints at z = 0.
            let a = cyl.vertices[cyl.half_edges[he].origin].position;
            let b = cyl.vertices[cyl.half_edges[twin].origin].position;
            a.z.abs() < 1e-9 && b.z.abs() < 1e-9
        })
        .expect("cylinder has a base edge");
    let specs = vec![FilletSpec {
        edge: base_edge,
        radius: FilletRadius::Constant(0.1 * PART),
    }];
    let filleted = fillet_edges(&cyl, &specs, &FilletOptions::default(), None)
        .expect("cylinder base fillet succeeds")
        .brep;
    let boss = axis_box(Point3::new(0.5, -0.25, 0.75), Point3::new(1.5, 0.25, 1.25));
    let measured = best_of(5, || {
        let r =
            popkern_bool::union_ref(&filleted, &boss, None).expect("torus-carrying union succeeds");
        assert!(
            r.faces.len() >= filleted.faces.len(),
            "union must keep the filleted body's faces (got {})",
            r.faces.len()
        );
    });
    // Measured 24.24 ms best-of-5 release (2026-08-14) × 5 ≈ 125 ms.
    assert_budget("torus-carrying cylinder union", measured, 125);
}

/// The 64-slot disc (the six-axis arm's R4 fixture, PK-743): the 64th
/// slot cut against the first. Point-in-face tests visited every hole
/// in full: the clip's hole containment sampled each hole contour, each
/// classification ray hit sampled each inner loop, and every fragment
/// sample walked every edge of the body. Conservative boxes (pcurve
/// forms, edge curves) skip them with the same verdicts. Measured
/// 3.76-3.81 interleaved (slot 0 ~20 ms, slot 63 74-78 ms); with either
/// contour prescreen off 6.9-7.6 on a quiet machine. Heavy contention
/// compresses the ratio (a control read 4.06 at load 30), so the gate
/// sat at 4.6: it can pass under load, never fail because of it.
/// PK-802 then took the walk off untouched faces (identity fragments),
/// off a cap's far slot holes (peeled holes), the quadratic node
/// lookup out of graph build, and rays out of points beyond the
/// closed body's box: 2.97-3.05 (slot 0 ~9.9 ms, slot 63 ~30 ms).
/// Then unsplit open edges kept their pcurves (no refit of every
/// untouched edge), kept-pcurve checks stopped searching, check 9
/// skipped carried edges, the span registry was indexed and de Boor
/// scratch shrank: slot 0 ~8.3 ms, slot 63 ~21.5 ms, 2.58-2.59. The
/// serve postprocess then kept its validity verdict across passes that
/// edit nothing, built face adjacency once, skipped straight NURBS in
/// rim promotion, stopped "repairing" twin-side closed rims, and audits
/// winding on straight aperiodic pcurves by their ends: slot 63 ~18.2
/// ms, 2.10-2.16. Then the pcurve recompute stopped fitting planar rims
/// whose exact pcurve replaces the fit — a CONSTANT every boolean paid,
/// so the ratio rose while both cuts sped up: slot 0 ~4.9 ms, slot 63
/// ~15.5 ms, 3.17-3.24, gate 3.9 (the body-proportional excess, ~10.5
/// ms at 252 extra faces, is what PK-802/804 track). The rest is
/// per-face constants in graph build, assembly and whole-body passes.
/// The local scope (PK-813/814) then carried the far faces and holes,
/// and stopped recomputing per-boolean constants over the whole body
/// (dense scope and carry maps, kept ray windows and hole boxes, the
/// region filter skipping carried holes): slot 0 ~3.8 ms, slot 63 ~6.8,
/// 1.77-1.83, gate 2.3 (merge alone 1.48-1.51). The serve tail then
/// stopped re-validating a body the merge had validated (pcurve-only
/// steps keep the verdict), and normalizes only the faces the cut
/// touched (PK-815): slot 63 ~5.7 ms, 1.46-1.50, gate 1.8. It drifted
/// back to 1.81-1.88 (PK-1032) through whole-body scans in the
/// intersection stage, ~1.3 ms at slot 63: face boxes sampling every
/// two-point NURBS edge, the pierce scan rebuilding a holed cap's
/// window for each tool edge, edge-in-face sampling every edge, the
/// edge-overlap pass's per-pair map lookups, and the BVH walking the
/// disc's own face overlaps. Each now prefilters by the other
/// operand's hull or computes once per face: intersection costs the
/// same at both slots, 1.48-1.52.
/// Every result then kept its check report (check reports, PK-1422): a
/// content digest and the serving check of the result, each proportional
/// to the body (measured at slot 63, 259 faces: digest 0.35 ms, check
/// 0.36 ms; at slot 0 about 0.02 ms), about 0.15 on the ratio; paired
/// runs read 1.64-1.88 against 1.8, the gate failing a third of runs on
/// the merged tree. Temporary containment, gate 1.95 (1.8 plus the
/// measured share): PK-1442 (local checks from the edit journal, the
/// digest retired) makes the cost proportional to the change and
/// restores the gate to 1.8.
#[test]
fn slotted_disc_late_cut_stays_near_the_first() {
    if debug_skip("64-slot disc, slot 63 vs slot 0") {
        return;
    }
    let _tol = tol();
    let slot = |k: usize| {
        let a = std::f64::consts::TAU * k as f64 / 64.0;
        let (ca, sa, w) = (a.cos(), a.sin(), 0.6);
        let pts = [
            Point3::new(22.0 * ca + w * sa, 22.0 * sa - w * ca, -1.0),
            Point3::new(27.0 * ca + w * sa, 27.0 * sa - w * ca, -1.0),
            Point3::new(27.0 * ca - w * sa, 27.0 * sa + w * ca, -1.0),
            Point3::new(22.0 * ca - w * sa, 22.0 * sa + w * ca, -1.0),
        ];
        at(
            BRep::prism(&pts, Vec3::new(0.0, 0.0, 1.0), 4.0).expect("slot prism"),
            DISC,
        )
    };
    let cut = |body: &BRep, k: usize| {
        boolean(BoolOperation::Subtraction, body.clone(), slot(k), None).expect("slot cut")
    };
    let disc = at(BRep::cylinder(30.0, 1.5).expect("disc"), DISC);
    let mut body = disc.clone();
    for k in 0..63 {
        body = cut(&body, k);
    }
    // Interleaved, so both sides of the ratio see the same contention.
    let (mut first, mut last) = (Duration::MAX, Duration::MAX);
    for _ in 0..7 {
        let t0 = Instant::now();
        cut(&disc, 0);
        first = first.min(t0.elapsed());
        let t0 = Instant::now();
        cut(&body, 63);
        last = last.min(t0.elapsed());
    }
    let ratio = last.as_secs_f64() / first.as_secs_f64().max(1e-9);
    eprintln!(
        "perf budget [slotted disc]: slot 0 {first:?}, slot 63 {last:?}, ratio {ratio:.2} (gate 1.95)"
    );
    assert!(
        ratio <= 1.95,
        "the 64th slot cut costs {ratio:.2}x the first ({last:?} vs {first:?}) > 1.95"
    );
}

/// The symmetric case (PK-816): a small target unioned with the 64-slot
/// disc as the TOOL costs what the mirrored union (the disc as target)
/// does. The tool's far faces never formed fragments once it was scoped
/// like the target: before, the boss ∪ disc union paid every slot wall's
/// graph entities, identity fragment, classification and serve-tail
/// pass (11.1 ms against 8.3 for disc ∪ boss, 1.34); scoped, 1.09-1.13
/// interleaved. Control: with the tool's scope off, 1.46 fails the gate.
#[test]
fn a_small_target_with_the_slotted_disc_as_tool_costs_as_its_mirror() {
    if debug_skip("64-slot disc as tool vs as target") {
        return;
    }
    let _tol = tol();
    let slot = |k: usize| {
        let a = std::f64::consts::TAU * k as f64 / 64.0;
        let (ca, sa, w) = (a.cos(), a.sin(), 0.6);
        let pts = [
            Point3::new(22.0 * ca + w * sa, 22.0 * sa - w * ca, -1.0),
            Point3::new(27.0 * ca + w * sa, 27.0 * sa - w * ca, -1.0),
            Point3::new(27.0 * ca - w * sa, 27.0 * sa + w * ca, -1.0),
            Point3::new(22.0 * ca - w * sa, 22.0 * sa + w * ca, -1.0),
        ];
        at(
            BRep::prism(&pts, Vec3::new(0.0, 0.0, 1.0), 4.0).expect("slot prism"),
            DISC,
        )
    };
    let mut body = at(BRep::cylinder(30.0, 1.5).expect("disc"), DISC);
    for k in 0..63 {
        body = boolean(BoolOperation::Subtraction, body, slot(k), None).expect("slot cut");
    }
    let pts = [
        Point3::new(-2.0, -2.0, 1.4),
        Point3::new(2.0, -2.0, 1.4),
        Point3::new(2.0, 2.0, 1.4),
        Point3::new(-2.0, 2.0, 1.4),
    ];
    let boss = at(
        BRep::prism(&pts, Vec3::new(0.0, 0.0, 1.0), 2.0).expect("boss"),
        DISC,
    );
    let union = |a: &BRep, b: &BRep| {
        boolean(BoolOperation::Union, a.clone(), b.clone(), None).expect("union")
    };
    let intersect = |a: &BRep, b: &BRep| {
        boolean(BoolOperation::Intersection, a.clone(), b.clone(), None).expect("intersection")
    };
    // Interleaved, so both sides of the ratio see the same contention.
    let (mut mirror, mut symmetric) = (Duration::MAX, Duration::MAX);
    let (mut disc_first, mut boss_first) = (Duration::MAX, Duration::MAX);
    for _ in 0..7 {
        let t0 = Instant::now();
        union(&body, &boss);
        mirror = mirror.min(t0.elapsed());
        let t0 = Instant::now();
        union(&boss, &body);
        symmetric = symmetric.min(t0.elapsed());
        let t0 = Instant::now();
        intersect(&body, &boss);
        disc_first = disc_first.min(t0.elapsed());
        let t0 = Instant::now();
        intersect(&boss, &body);
        boss_first = boss_first.min(t0.elapsed());
    }
    // The boss is an inward prism and the disc outward (PK-913): disc ∩
    // boss declined on the cellular path and served only through the
    // mixed-sense rescue rerun (17 ms against 6.5 for boss ∩ disc) until
    // the shared records' winding flips the inward operand's fragments.
    let crossed = disc_first.as_secs_f64() / boss_first.as_secs_f64().max(1e-9);
    eprintln!(
        "perf budget [mixed-sense intersection]: disc ∩ boss {disc_first:?}, boss ∩ disc {boss_first:?}, ratio {crossed:.2} (gate 1.25)"
    );
    assert!(
        crossed <= 1.25,
        "disc ∩ boss costs {crossed:.2}x boss ∩ disc ({disc_first:?} vs {boss_first:?}) > 1.25"
    );
    let ratio = symmetric.as_secs_f64() / mirror.as_secs_f64().max(1e-9);
    eprintln!(
        "perf budget [disc as tool]: boss ∪ disc {symmetric:?}, disc ∪ boss {mirror:?}, ratio {ratio:.2} (gate 1.25)"
    );
    assert!(
        ratio <= 1.25,
        "the disc as tool costs {ratio:.2}x the disc as target ({symmetric:?} vs {mirror:?}) > 1.25"
    );
}

/// Four rods crossing near one point, partitioned and their union
/// selected (PK-1046, design 7.4): one complex over all four, against
/// the pairwise fold's 0.34 s. Measured 0.29 s best-of-3 (2026-11-03;
/// 2.2 s at five rods before record crossings split their records
/// directly instead of through the general node splitter, which
/// restarts its scan after every split).
#[test]
fn four_rod_partition_within_budget() {
    if debug_skip("four-rod partition") {
        return;
    }
    let rods: Vec<BRep> = (0..4)
        .map(|k| {
            BRep::cylinder(0.4 + 0.03 * k as f64, 3.0)
                .and_then(|c| c.transform(&Transform3::translation(0.0, 0.017 * k as f64, -1.5)))
                .and_then(|c| c.transform(&Transform3::rotation_y(std::f64::consts::FRAC_PI_2)))
                .and_then(|c| c.transform(&Transform3::rotation_z(0.3 * k as f64 + 0.05)))
                .map(sized)
                .expect("rod")
        })
        .collect();
    let refs: Vec<&BRep> = rods.iter().collect();
    let measured = best_of(3, || {
        let p = popkern_bool::partition(&refs).expect("partition");
        p.select(
            &popkern_bool::SetExpr::Any,
            &popkern_bool::BoolOptions::default(),
        )
        .expect("union");
    });
    assert_budget("four-rod partition", measured, 1450);
}
