# popkern

BRep geometry kernel in Rust. AGPL-3.0 license.

This file is the working guide for anyone changing popkern, human or
coding agent. `CLAUDE.md` imports it.

## Project Structure

```
crates/popkern-math        Portable transcendentals, intervals, roots, exact arithmetic: same bits natively and in wasm (leaf crate)
crates/popkern-core        Topology, geometry, validation (depends: math only)
crates/popkern-constraint  2D constraint solver (depends: math only)
crates/popkern-bool        Boolean operations (depends: core)
crates/popkern-draft       Draft/taper (depends: core)
crates/popkern-blend       Fillets and chamfers (depends: core)
crates/popkern-fastener    Parametric fasteners: threads, screws, nuts, holes (depends: core, sketch, sweep, bool, blend)
crates/popkern-hinge       Parametric hinges: butt, print-in-place, piano, living (depends: core, sketch, bool, fastener)
crates/popkern-io          STEP import/export (depends: core)
crates/popkern-mesh        Tessellation (depends: core)
crates/popkern-sketch      Sketch-to-BRep bridge (depends: core, constraint)
crates/popkern-sweep       Sweep and loft operations (depends: core, bool)
crates/popkern-shell       Shell and offset operations (depends: core, blend, bool)
crates/popkern-measure     Measurement queries (depends: core, mesh)
crates/popkern-viz         Debug visualization + headless render + surface analysis (depends: core, mesh, measure)
crates/popkern-part        Code-first part API (depends: core..shell, io, mesh)
crates/popkern-generative  Generative design as a part feature: density design -> faceted body (depends: part, mesh, analysis, analysis-brep, analysis-setup)
crates/popkern-history     Parametric feature tree (depends: most of the above)
crates/popkern-script      Scripting-surface recorder (depends: core..history, part)
crates/popkern-assembly    Assemblies: part definitions + placed instances, STEP product structure, .pkn v5 (depends: script, io)
crates/popkern-rhai        Embedded Rhai skin over the recorder (depends: script, assembly)
crates/popkern-project     Projects: folders of ordered migration scripts → one document (depends: rhai, assembly)
crates/popkern-server      `popkern serve`: popkern live self-hosted, projects on disk + native sessions (depends: live, project)
crates/popkern-cli         `popkern run` / `build` / `new` / `serve` commands (depends: rhai, project, server, script, viz)
crates/popkern-live        Browser engine for popkern live, wasm-bindgen (depends: rhai, script, mesh, measure)
crates/popkern-examples    Showcases + cross-crate integration tests (depends: everything)
crates/popkern-analysis           Thermal + structural analysis solver (depends: math only)
crates/popkern-analysis-brep      BRep -> AnalysisModel adapter, face selectors (depends: analysis, core, mesh, measure)
crates/popkern-analysis-setup     Analysis setup file format, TOML (depends: analysis)
crates/popkern-analysis-cli       `popkern-analysis run part.step setup.toml` (depends: the above, io, viz)
crates/popkern-analysis-fixtures  Frozen STEP fixture generator for the physics suite
```

## Dependency Rule

Dependencies flow forward only: Math → Core/Constraint →
Bool/Draft/Blend/IO/Mesh/Sketch → Sweep/Shell/Fastener/Measure/Viz →
Hinge → Part → Generative → History → Script → Assembly → Rhai →
Project → Live → Server → CLI/Examples. No reverse imports. Enforced
by `tools/structural-tests/tests/structural_dep_direction.rs`.

The analysis crates sit beside this chain: the solver at the Math tier,
the adapter at the Measure tier, and only generative (the Part-tier
feature), live, server, cli and examples may depend on them
(`structural_analysis_dep_direction.rs`).

## Quality Gates (run before every commit)

```
cargo fmt --check
cargo clippy -- -D warnings
cargo test
```

All three must pass. CI enforces the same checks.

**Two test suites:** the kernel suite (`tools/quality-check.sh --full`,
the default nextest profile) leaves out the analysis crates but keeps
the adapter's unit tests as a smoke set; the physics suite
(`tools/quality-check.sh --physics`, its own `target/physics`) runs
them. Run the physics suite when an analysis crate changes, when its
frozen fixtures (`tests/fixtures/analysis`) are regenerated, and before
a push touching popkern-io, -mesh, -measure or -core.
`-p popkern-analysis` on the default profile selects nothing: use
`--profile physics`.

`rust-toolchain.toml` pins the toolchain, so local clippy and rustfmt
match CI. Bump it deliberately, with the new version's clippy findings
fixed in the same commit.

## Working Style

- Research the codebase before editing. Never change code you haven't read.
- Aim for commercial-grade kernel behavior over quick wins. Commercial-grade
  means: complete behavior over narrow demos; robust handling of degeneracy,
  tolerances, and numeric edge cases; correct by construction when possible, by
  explicit repair otherwise; measured acceptance via validation or numeric
  gates (not visual inspection or a single favorable fixture); semantic
  ownership preserved (faces, edges, loops, generated features keep their roles
  and stable names); rollback/containment for risky operators; explicit
  fallback boundaries that record why the stronger path didn't apply;
  observability for hard geometry failures (structured errors, reproducible
  cases, debug artifacts).
- Quick fixes are acceptable only when they are also the commercial-grade
  solution, or are explicitly recorded as temporary containment with a
  follow-up issue.
- Do not defer hard kernel work merely because it is difficult. If uncertainty
  blocks implementation, plan explicit exploration and then revise the design.
- Use semantic domain names that describe the CAD/kernel concept: intersection
  graph, tolerance band, loop classifier, edge provenance, surface trim domain,
  repair action, rolling-ball contact, apex patch. Do not let planning labels
  ("Path A", "Plan B", "Phase 2", `temporary_builder`, `new_new_solver`) become
  code, API, or long-lived document names.
- When reviewing, lead with gaps that prevent commercial-grade quality:
  incomplete reasoning, hidden temporary assumptions, missing tests, missing
  observability, ambiguous naming. Summaries are secondary to finding flaws.

## Code Rules

- No .unwrap() or .expect() in library code — use ? or typed errors (thiserror)
- No unsafe anywhere in the workspace
- No source file > 500 lines — split into submodules
- All pub items need /// doc comments
- All errors use #[derive(thiserror::Error)]
- Geometric tolerance is always an explicit parameter, never global state
- Transcendentals go through `popkern_math::PortableMath` (`x.psin()`,
  `y.patan2(x)`, also re-exported as `popkern_core::geometry::PortableMath`),
  never the inherent `f64::sin` family: the platform libm differs in the
  last ulp natively vs wasm, and one script would build two different
  parts. Enforced by `structural_portable_math` (tests exempt).
- No print-trace as the artifact of kernel learning. Findings from probes must
  be promoted to structured diagnostics, classifier output, or repair reports
  that tests can assert. Local text traces are fine for transient exploration
  but must be removed or promoted before commit.

## Design Invariants

1. Topology and geometry are separate layers (topology references geometry, not reverse)
2. Data model is a DAG — no ownership cycles
3. Boolean operations are transactional (succeed completely or fail)
4. Euler operators are the only topology modification path
5. Geometric tolerance is explicit (no global state)

**Every accepted topology/geometry change must state or encode:**
- Invariants it preserves
- Validation and postconditions it must pass
- Rollback or fallback behavior on failure
- Diagnostics produced when it declines or fails
- Why the solution is not fixture-specific
- How it preserves semantic ownership and stable handles/names
- Which tolerance is used and why that tolerance is local and explicit

## Testing

- 100% line coverage target for all crates
- Reference models in tests/fixtures/ with known-correct topology
- Geometric validation: Euler characteristic, manifold edges, vertex valence
- Structural tests (`tools/structural-tests/tests/structural_*.rs`) enforce
  architecture rules

## Rendering & Visualization

**External viewer (f3d):** validates STEP exports against OpenCASCADE:
```bash
f3d --output out.png --resolution 800,600 --edges --up +Z file.step
# Requires a display server or OSMesa.
```

**Built-in CPU renderer** (no GPU required):

```bash
# Render a showcase example
cargo run --bin boolean_showcase    # outputs examples/output/boolean_showcase.{step,png}

# Headless render any BRep (from code)
popkern_viz::headless::render_to_png(&brep, &camera, 800, 600, path, true)
# render_to_png auto-falls-back from GPU to CPU software renderer
```

If you change geometry output, render it and look at the result.

## Parameter Range Conventions

`SurfaceGeometry::parameter_range()` returns `(±∞, ±∞)` for planes/cylinders. Never pass these raw to the intersection solver. Three bounded alternatives exist in `popkern_core::geometry::uv_projection`:

| Function | Padding | Use case |
|---|---|---|
| `bounded_parameter_range` | 50%, min 1.0 (scaled down for faces under 0.5) | Boolean intersection solvers (need headroom) |
| `tight_bounded_parameter_range` | 5%, min 0.05 (scaled down for faces under 0.5) | Tessellation, AABB sampling |
| `exact_bounded_parameter_range` | 0% | Self-intersection validation |

All three take face vertex positions from `BRep::face_outer_loop_positions(face_handle)`.

## Known Gotchas

- **Seam edges** — edges where `face_1 == face_2` (e.g., cylinder seam). Can't be filleted. The fillet analysis rejects them, but other operations should also check.
- **`validate()` vs `validate_all()`** — `validate()` is the fast path (structural + geometric, no self-intersection). `validate_all()` adds the expensive O(n^2) self-intersection check. Don't call `validate_all()` in hot paths. Both are
  profiles of one check table (`validation/report/`, FD2): `BRep::check`
  returns a `CheckReport` naming every check that ran, was skipped (by
  profile, at the first failure, or for a precondition) or passed only
  where it could measure (`unmeasured`: missing geometry, undecided
  windings, face pairs past the self-intersection budget, PK-1440);
  `checked_clean()` is the strict answer. A body keeps its last report
  (`check_and_keep`) while a content digest says it is unchanged
  (`check_report()`; names are not content). What is wrong with a body
  is one vocabulary, `Defect` (a `ValidationError` or a typed
  `QualityDefect`, no strings: `structural_defect_vocabulary`); healing's
  analysis is the table's `Healing` profile and its records carry the
  defect, never a description. A face without a surface is invalid
  (`SurfacePresence` in `validate_all`); an edge without a curve is
  legal (a tolerant edge) and reported unmeasured. Every kernel entry
  point keeps a serving report on the bodies it returns (`kept_report!`
  as its whole body; `structural_check_entry_points` lists them, with
  `check_entry_points.txt`); check 9 remembers pairings found on their
  surface by content (`curve_surface_memo`, passes only). Part reads the
  kept report and holds its operation's decisions (`Part::decisions`,
  `check_report`); each replayed feature's row holds the reports of the
  bodies it touched (`FeatureReport::checks`, a defect a warning row,
  the feature still serving); script `Model::check`, Rhai `m.check`.
  Local checks from the journal, which retire the digest, are
  PK-1442's. Check 9's memo remembers a side only when none
  of its samples deviated (a deviation is no proof: another seed may
  find a witness), never by the edge's worst, which its mate may
  already hold (PK-1444). Euler operators check their own links where
  they change them (`euler/contract.rs`, `BRep::local_link_defects`:
  the fins they touched, their neighbours, loops and vertices, by the
  global checks' own predicates); an operator answers only for the
  defects it introduced. Transactional operators return
  `CoreError::Postcondition { operation, defects }` (a
  `TopologyOperation` and typed `PostconditionDefect`s) with the body
  unchanged; in-place ones (splits, glues, `kvr`, `kve`,
  `imprint_edge`) panic naming themselves where `debug_assertions` or
  core's `topology-checks` feature is on (the corpus replay's test
  profile included), and run nothing in release. A fin's end is
  `BRep::fin_end`, for every junction test (a mate may leave the same
  vertex on sheets of opposite orientation).
  `Mechanism::TopologyPostconditions` turns them off for a control
  (`CORPUS_DISABLE=TopologyPostconditions`). Pairs of faces the
  self-intersection scan marched apart are remembered per thread, keyed
  by both faces' content (surface, loops, pcurves, edges, vertices, their
  tolerances) and the body's tolerance, and answered again without
  marching, still counted in the pair budget (`self_intersection_pair_memo`,
  PK-1405; `self_intersection_memo_stats`). Only "apart" is remembered.
- **`find_starting_points` queue cap** — capped at 50k pairs. Near-coincident NURBS surfaces may produce incomplete results (missing branches); faces that are one place are found first and never reach it.
- **One place (PK-1428)** — whether two faces lie within the reach of
  each other over the area both cover has one answer,
  `BRep` faces through `topology/same_place.rs` (`FaceArea::lies_with`,
  `continues`) and surfaces through `geometry/same_place`
  (`surfaces_lie`: the numbers, a bound, then measuring; the same, apart,
  or the same over a part only). `structural_same_place` refuses another
  test of it; `same_surface_tests.txt` lists the exceptions. A boolean
  asks once, before any curve is solved (`coincidence/detect.rs`): being
  near does not chain, so each group of faces has a leader none of the
  others stands apart from, and the widest link is cut until it has
  (`groups.rs`; `Mechanism::SamePlaces`). A looser fit
  (`BoolOptions::fit`, Rhai `#{ fit: d }`, never the default) moves no
  threshold: faces of a later body within it are brought onto the
  earlier body's before the boolean (`coincidence/fit.rs`,
  `BRep::bring_faces_onto`), the joined edges of the result stamped with
  the gap, each gap a `GapClosed` record and report warning; more than a
  quarter of an edge or wall beside such a face is
  `BoolError::FitTooLarge`. A decline where faces stand up to a hundred
  resolutions apart says so (`gap_to_close`). A vertex ball a body
  brought in wider than the vertex table's growth cap is no growth
  (`ResolutionOptions::allowed`).
- **The table of pairs (PK-1428)** — which way two surfaces are met is one
  whole `match` over their kinds (`intersection/surface_surface_table.rs`):
  each pair's methods, best first, as rungs of a ladder, marching last and
  only with a recorded reason. Cylinders, cones and balls in any position
  are met by running the straight lines of one through the other, a ring by
  running its circles (`intersection/swept_roots/`): the places where
  branches turn, cross or leave the window are solved for first, so none is
  missed or jumped, and the points along a branch are roots, never steps.
  A cone's window ends at its tip; what lies on the half past it is not on
  the cone asked for. Two simple surfaces at an angle have this one answer
  (a plane and a ring too). Where they stand within the resolution of
  touching they touch: the equation is shifted by what it lacks there
  (`level_shift.rs`), so the branches cross at the place or end there; a gap
  no shift can close declines `SweepDeclined::NearTouch`, never curves that
  pass each other by.
  Every followed or fitted curve is proved against both surfaces before it
  is given out (`SurfaceSurfaceIntersectionResult::proved`,
  `certify/curve_bound.rs`; the body's own self-intersection check goes
  without), and its account says how it was made and why it ends.
- **One follower (PK-1428)** — one marcher follows every followed curve; a
  user hands it the equations the curve holds to (`Holds::Crossing`,
  `Holds::Touching`) and where it ends (`Until`, `marching_rules.rs`). Its
  step comes from the curve's bend and the fit, never from a multiple of the
  tolerance. A seed inside a touch's zone is a point and is not followed:
  there the surfaces lie within the resolution of each other and any
  direction holds (one scene took 13,446 steps each way). A
  connector or a seam between two known places is followed from between
  them, one way to each (`crossing_between.rs`), since no curve sets out from
  a tangent end. An arm's own end is not drawn to a patch's edge, and the
  junction refinement leaves tangent ends where they are.
- **Charts beside a tip or a pole (PK-1428)** — a run's pcurve is followed
  in steps no longer than the curve stands from the axis its chart turns
  about (`merge/walk/chart_embedding_follow.rs`); at the pole itself the
  longitude is the one the curve leaves along, not the chart's zero; and rays that leave a node
  within the tie band of each other are ordered by their angle in space,
  not in a chart stretched there (`chart_metric.rs`).
- **Chains (PK-1428)** — an intersection curve is cut to its two faces in
  one place, `popkern-bool/src/chains/`, and nothing after it cuts,
  filters or joins records again. Each boundary edge of a face is solved
  against the other face's surface once per pair, so every curve through a
  place is cut at one point. A curve passes a place it can't be told apart
  from: its distance off both surfaces over the sine they cross at, bounded
  by how they bend apart where they touch (`leeway.rs`), read there and
  never the most a curve is allowed. A stretch between two cuts is read at
  stations clear of the boundary, inside, outside, along an edge or a
  touch; stations that disagree mean a missed cut, which is searched for,
  never outvoted (`reading.rs`). A touch or an overlap is a crossing only
  where a step past it leaves the edge, never at a loop's own parameter
  end. A curve is cut too where it crosses a seam (`seams.rs`) and where a
  many-turn face, a thread's root, passes from one turn to the next with no
  seam edge there (`turns.rs`). Exactly the resolution off an edge is
  along it (`within_linear`, never a bare `linear()`), a stretch outside
  one face is not asked about the other, and a curve passes a point
  wherever a step of it, halved while it bends, comes nearest
  (`passes.rs`). What can't be decided declines
  `ChainDeclined`. No piece lies in one face alone, so there are no trim
  residues. Splitting a body along its own curves (self trims, imprints)
  cuts them by the same readings and imprints each piece with
  `BRep::imprint_curve` (`split.rs`).
- **Tiny edges and slivers (PK-1428)** — an edge whose two ends are one
  vertex by the vertex table, and that stays within that vertex's reach, or
  runs out and back along itself, is taken out in one step after the curves
  are cut and before faces are walked (`merge/tiny_edges.rs`,
  `TinyEdgeCollapsed` with its length and why); the reach is the table's,
  never the zone of a touch. An edge between two vertices stays, however
  short. A finished body's slivers are measured, not guessed from corners
  (`slivers/measure.rs`): a face's width is the farthest a point of one side
  stands from the other, the limit the resolution and no more than a tenth of
  what the least neighbour stands out. Each kind (`SliverKind`: long edge,
  short edge, ring, thin) has one cure (`slivers/cure.rs`), tried on a copy
  that is checked and dropped if it fails; a sliver beside a sliver is left
  and said (`SliverLeft`, a skip row in the feature's report). Controls:
  `Mechanism::TinyEdges`, `Mechanism::SliverCures`.
- **Kinds asked by name, errors as data (PK-1428)** — in popkern-bool and
  core's intersection code (`geometry/intersection`, `geometry/edge_triple`) a
  place that tests one kind of surface, curve or answer by hand is on
  `tools/structural-tests/kind_tests_kept.txt` with its reason, or the
  structural test fails. One question about a kind has a name on the kind
  (`SurfaceGeometry::is_plane`, `is_torus`, `as_nurbs`, `is_free_form`,
  `CurveGeometry::bends`, `is_line`, `angular_span`); anything else is a whole
  `match`. A `_ => false` hid balls and rings from the blend's test for a
  stale curve, and a chamfer on a domed pin laid one half of the dome's rim
  over the other. popkern-bool's errors carry what went wrong as data
  (`error_faults.rs`, `error_scope.rs`), never as text.
- **Measures that lost digits (PK-1428)** — a NURBS curve's nearest point is
  found by its control boxes; an outline is sampled at its knots and where it
  bends; and a circle seen on a turned plane takes its two radii from half
  sums and half differences (`decompose_2x2`), never from the root of a
  difference of squares, which put a rim 1.2e-8 off itself.
- **Touches, and what stands beside them (PK-1428)** — the arms of one touch
  end on one place (`chains/touch_ends.rs`), and an edge that dips through a
  surface and back within the resolution is cut at the top of its bulge
  (`chains/bulge.rs`). A touch that two crossings of the edge stand for is no
  place (`straddled_touches.rs`). Two arms with nothing between them part
  nothing, one of two copies of a curve stays, and a wedge that opens past a
  seam is no lens (`chains/lenses.rs`). A trace that never leaves a tangent
  crossing's zone is the crossing (`marching_crossing_round.rs`). Two pieces
  with nothing between them are one patch, the gap read from both surfaces
  (`complex/thin_patch.rs`): from one alone half a ball was its own disc.
- **Seams and poles, again (PK-1428)** — a face's chart window is its loop's
  joined run. Faces are not joined across a piece of a seam one of them keeps
  (`postprocess/seam_piece.rs`). A crossing cut by seams is ordered once,
  where it is longest (`complex/radial_arms.rs`). A normal's sense and a
  bending at a pole are read beside it, never from the raw product there. A
  many-turn face with no seam edge is cut at its chart's zero
  (`chains/turns.rs`). A ring that takes both sides of its own edges is a
  whole ball's outline up its seam and back, not an empty ring
  (`ring_runs_out_and_back`): an untouched ball was dropped by that.
- **Coincident faces go to the arrangement (PK-1428)** — the whole-body
  relation (apart, A in B, B in A) answers only where no curve is met and no
  faces lie on each other (`as_wholes` in `operation.rs`).
- **Free-form nearest points (PK-1428)** — found by span boxes, then a
  lattice laid a span at a time with a bound on how far the surface bends
  between its places (`nurbs_surface/nearest.rs`). A walk starts only where
  that bound lets the surface come nearer; without it an arm assembly made
  6.8 million walks for nothing.
- **Curves proved once (PK-1428)** — a curve's proof against its two surfaces
  is remembered by content (`certify/curve_bound_memo.rs`), and a curve is
  never refitted onto its vertices. A plane leaning a hair off a cylinder's
  axis is met by the arcs beside the face (`plane_cylinder_arcs.rs`); lines
  and circles stand for such a section only while nobody can tell them apart.
- **Pieces and boxes (PK-1428)** — what a body falls into is
  `separate_pieces` (`topology/brep_pieces.rs`), each piece with a region of
  its own. A body's tight box is `BRep::bounding_box`; `extent_box` answers
  a safety question and may be larger. An angle or a latitude never comes
  from an arccosine without a row in its register.
- **Nudging (PK-1428)** — `nudge::boolean_with_nudge`, an opt-in, runs a
  boolean that declined between two named faces again with the smaller of
  them a few resolutions along its normal. Only that face and what hangs off
  it moves (`BRep::bring_faces_onto`); its pieces in the result are brought
  back onto the surface it came from, and a result that needs a wider
  tolerance for it declines (`NudgeNotReturned`).
- **A clamped closed chart runs on past its seam (PK-1428)** — on a
  rational ball the end span carried on stays on the ball, so parameters
  past the seam name a real point and the ones a period back name
  another. Whoever wraps a point's parameters checks they still name it
  and finds it again where they don't (`named_again`, `on_windows`); an
  unchecked seed marched onto another branch and the boolean served a
  wrong body. A run's direction at its end is the curve's own: the end
  segment is halved until it agrees (`chart_embedding_ends.rs`), never
  replaced by a coarse chord.
- **Non-manifold boolean results decline** — operands touching only
  along an edge, a line or at a point make a result with zero-thickness
  contacts. `boolean()` returns `BoolError::NonManifoldResult` with the
  contact locations instead of serving coincident duplicate edges or
  vertices, or separate shells that touch. No single body holds lumps
  that touch without sharing, and nothing is recorded (PK-1115):
  `NonManifoldPolicy::SplitToManifold` serves separate manifold bodies,
  each valid alone, from the `_bodies` entry points (`boolean_bodies`,
  `nary_boolean_bodies`, `nary_boolean_where_bodies`,
  `Partition::select_bodies`, `symmetric_difference_bodies`; Part's
  `boolean_bodies_with`), the single-body ones declining with
  `BoolError::SplitIntoBodies` (a solid touching itself has no separate
  bodies and declines; in the feature tree each piece is its own body,
  see N-body operations). `NonManifoldPolicy::General` serves
  one general body: the split pieces glued where they touch, found
  from their geometry alone (`BRep::glue_touching`, PK-1117: every
  piece given a vertex at each contact point, its own, its edge split
  there or a vertex loop of its face; each contact curve, an edge or
  tangent ruling lying across a face, imprinted there by
  `BRep::imprint_edge`; then `glue_coincident`: one vertex, one ring in
  radial order; a glue that declines is
  `BoolError::GeneralBodyDeclined`, a `GeneralDeclined` shadow line),
  and general operands enter as their manifold pieces
  (`BRep::separate_at_contacts`, an intermediate; `split_to_manifold`
  returns them as separate bodies), in two-body and N-ary booleans
  alike (Rhai `non_manifold: "general"`). An old document's stored
  contact list loads and is ignored. The cell complex
  (`popkern-bool/src/complex/`) decides membership by region and is
  the first rung of the `boolean selection` ladder: the complex, the
  complex split into bodies (a non-manifold result under a serving
  policy), then the cellular classifier (a `PrimaryFallback` shadow
  line). It is climbed inside the `boolean extent` ladder (near faces,
  whole bodies), and nothing runs twice over one arrangement. A test can
  make the cellular classifier primary (`Mechanism::ComplexPrimary` off,
  see Mechanism registry);
  `POPKERN_COMPLEX_SHADOW=1` (with `POPKERN_COMPLEX_SHADOW_LOG=<file>`,
  the cellular classifier primary) records its agreement with the
  cellular classifier, and `POPKERN_COMPLEX_ARTIFACT=<dir>` dumps a
  declined complex as JSON.
- **Pairs are kept, never found again (PK-1428)** — which fragment lies
  along which is decided once, where the pairs are made (`Links::of`,
  `popkern-bool/src/complex/links.rs`: an edge's key and direction for
  every graph half-edge, and the coincident copies), and read by the cell
  complex, the assembler, the account of origins and the partition. The
  assembler gives each side of an edge out once (`EdgeSides`,
  `cellular/edge_sides.rs`); a side left over or asked for twice declines
  `BoolError::UnmatchedSide { fault, at }`, never a search for a partner.
  Only a sheet's or a region's open edges may stay one-sided (`open`).
  `structural_one_link_table` refuses another partner search
  (`partner_searches.txt` lists the exceptions), and
  `structural_link_writes` counts the places in popkern-bool that write a
  body's links by hand (`link_writes_baseline.txt`, only falling): a
  finished body is changed through core's operators
  (`euler/nonmanifold/loose.rs`: `open_edge_side`, `drop_loose_edge`,
  `drop_loose_vertices`, `make_loop_outer`). A repair that edits a result
  is counted (`SubsumedPass`); edges bounding nothing are recorded and left
  (`postprocess/leftovers.rs`). Control: `Mechanism::EdgeLinks` off, in
  `tests/edge_links.rs`, a binary of its own because the switch acts on
  every thread.
- **Vertex table** — `popkern-bool/src/tolerance_zone/` resolves every
  intersection's candidate vertices together and decides the cellular
  graph's record-end vertices and paves, alone: a declined resolution
  declines the boolean (`BoolError::VerticesUndecided`, its candidates
  under `POPKERN_COMPLEX_ARTIFACT`), and no pass moves or joins a record's
  end after it.
- **N-body operations** — `popkern_bool::partition` builds one cell
  complex over N solids (`popkern-bool/src/partition/`); `select` /
  `nary_boolean` keep the regions a `SetExpr` accepts, `region_solids`
  and `split` keep each region as its own solid with the faces
  neighbours share (`Interface`), `imprint` classifies a target's faces
  (`FaceClass`). Operations declare accepted `BodyKind`s
  (`BoolError::UnsupportedBodyKind`). Coplanar faces between bodies
  are held (operand-qualified `FacePair`s); a region bounded by several
  shells (a body floating in another, an operand's cavity) keeps them
  together (`partition/region_nesting.rs`); sheets enter as laminae
  that cut regions without bounding volume (PK-978); vertex identity is one
  vertex table over every overlapping pair (W4, `partition/identity.rs`,
  `tolerance_zone/table_over.rs`, the table reading bodies through
  `tolerance_zone::operands::Operands`: each record's body pair):
  records of different pairs meet on a face of one body as one pair's
  records do, so a triple point is one vertex, and a candidate of
  another pair's record lies on a record only within the precise
  reach; the table is the partition's only identity authority, and a
  table that declines declines the partition (its reason in the
  error; the graph-identity rung and its crossing split were deleted,
  the full three-body tier's last declines being intersection curves
  ending off their surfaces, filed to hardening). A closed record's
  meeting beside its closure is refined across it
  (`meetings::wrapped_window`). The meeting search
  samples a long curve again near a short one it may cross
  (`meetings_sample::near_other`), searches each side of a refined
  meeting's bracket again for a second pass (two shallow crossings
  within one station, `meetings_foot::bracket_minima`), and meets
  records of different pairs passing within the search radius but
  not the reach where they come within the reach, one place per
  stretch at its nearest point (`meetings_candidates.rs`: two rims
  1.5e-6 deep in each other cross twice; one pair's records are
  placed at their exact contact instead).
  When a stage still declines, `nary_boolean` falls back to
  two-operand booleans, logged as a `PartitionFallback` shadow line.
  In the feature tree they are `Feature::Split { tools, keep }`,
  `NaryBoolean { tools, expr, non_manifold }`, `Imprint`, and
  `KeepPieces` / `SeparatePieces { source, rule }` (whole solids taken
  out by `popkern_bool::pieces`, names kept; a body made by
  `SeparatePieces` is chosen over the body its names point to). A
  split serves each kept piece as its own body, and a split-policy
  boolean each touching piece (PK-1120: no body holds lumps that
  touch): the node records its bodies (`FeatureNode::output_bodies`,
  its own body first), each keyed by a face name only its piece
  carried, names with lineage before positional generated ones; a
  replay serves the piece carrying the key as that body, a body whose
  key is gone takes the next unclaimed piece in order (a `Naming`
  fallback record), a gone piece leaves its body absent and a new
  piece gets a new body (`replay_outputs`); `FeatureTree::served_bodies`,
  script `Body::split` (returns the bodies) and `Body::served_bodies`,
  Rhai `b.split(..)` (an array) and `b.served_bodies()`; an
  imprint's face classes are recorded by stable name in its report row
  (`FeatureTree::imprint_class`, Rhai `m.imprint_class(name)`). Named from their history (the target's names carry, the
  rest by the operand entities they are pieces of). The shortcut oracle
  `POPKERN_SHORTCUT_ORACLE=1` runs the general path on every touching /
  containment shortcut and logs agreement (`ShortcutOracle`).
- **Body kinds are a contract** — `BRep::body_kind` reads the kind off
  regions, rings and vertex fans (`Empty`, `Acorn`, `Wire`, `Sheet`,
  `Solid`, `General`; a solid opened mid-edit is `General` until
  `settle_open_shells`). Operations gate at entry with
  `BRep::require_kind(operation, accepted)` (`CoreError::UnsupportedBodyKind`,
  carried by each crate's `Core`/`Topology` error) or, in booleans and
  the operations built on them, `popkern_bool::require_operand_kind`
  (`BoolError::UnsupportedBodyKind` with the operand index): chamfers,
  fillet edits, drafts, sweeps into a body, holes, hinges and booleans
  take solids; edge fillets (open caps at a sheet's boundary), corner
  blends, face blends, sheet booleans, partition and imprint solids or
  sheets; shell, offset and plane splits solids (or empty, answered
  with `NoFaces` or no pieces), thicken and the maximum safe offset
  solids or sheets (or empty);
  centroid and inertia solids (or empty); volume solids, general
  bodies (the sum of their solid regions, `region_volumes`) or empty;
  tessellation and area any kind.
- **Non-manifold Euler operators** — `euler/nonmanifold/`: acorns
  (`make_acorn`/`kill_acorn`), wire edges (`make_wire_edge`, joining
  the shells its ends lie in; `kill_wire_edge` splits a shell it
  disconnects and leaves a lone end an acorn), a lamina spanning a wire
  cycle (`make_face_from_wire_cycle`, geometry the caller's), a region
  behind a closed surface (`make_face_region(shell, side, kind)`), a vertex on a face's interior
  held as a vertex loop (`make_vertex_loop`/`kill_vertex_loop`: a loop
  of no fins naming its vertex, none of the face's boundary loops,
  `BRep::face_vertex_loops`, a `VertexUse::Loop`; STEP `VERTEX_LOOP`
  bounds; PK-1116), an edge imprinted across a face between two of its
  vertices (`imprint_edge`/`kill_imprinted_edge`: the face split in two
  between points of its outer loop, a hole joined to it, a spur into a
  vertex loop, a slit between two; PK-1117), and
  the glues that make one general body of touching pieces
  (`glue_vertices`, `glue_edges` with the ring in radial order and
  shells of one region joined across new wedges, `glue_faces` merging a
  facing pair, its edges and the gap between in one step), each with
  its inverse. Each checks every precondition before it changes the
  body (`EulerError`, carried by `CoreError::Euler`); counts move by the
  documented delta over `NonManifoldCounts`. Radial order is core's
  (`topology/radial_order/`, generic over `RadialFins`;
  `BRep::radial_order`, `order_ring`); the cell complex adapts its edges
  to it, and `validate_all` checks a ring of more than two fins is in
  radial order (`RingOrder`, `RingOrderUndecided`).
- **General bodies downstream** — `popkern_mesh::tessellate_general`
  meshes any kind: faces tagged with the regions behind and in front
  (`FaceRegions`: `two_sided` for sheets and laminae, `internal` between
  two solids), wire edges as polylines, acorns as points,
  `region_triangles` a solid region's boundary faced out of it;
  `popkern_measure::region_volumes` (and `body_volume` of a general
  body, their sum) sums each face's divergence term into the region
  behind and out of the region in front. STEP: `StepImportOptions::
  non_manifold = StepNonManifold::General` imports a self-touching
  `CLOSED_SHELL` as one general body (its pieces glued), and a general
  body exports as items in one representation (`export_general`):
  touching solids as OCC writes them (one `CLOSED_SHELL`, shared edges
  reused, a face between two solids listed once; cavities, touching ones
  one shell, in a `BREP_WITH_VOIDS`), sheets and laminae in a
  `SHELL_BASED_SURFACE_MODEL` (a closed sheet around a void a
  `CLOSED_SHELL` there), wires and acorns as a `GEOMETRIC_CURVE_SET`
  (trimmed curves, points), which import as wire bodies; under the
  general option the items touching or held in a solid merge back into
  one general body (`import_general::merge_touching_items`: glued where
  they coincide, a sheet glued on a solid's material side adopted as its
  lamina by `glue_edges`, free sheets, wires and acorns placed in the
  cell holding them by `fill_enclosed_cells`; PK-1114). Sewing with `allow_nonmanifold_edges` glues
  each pair into a ring in radial order (a third sheet onto a sewn edge,
  `GlueDeclined` when it cannot). `BRep::contacts()` lists where a body
  touches itself, from its topology (rings of more than two fins,
  vertices of several uses, a contact edge's ends).
- **Sheet booleans** — `boolean_with_sheets` decides sheet ∩ solid,
  sheet − solid, solid − sheet (pieces) and the union's appendage on
  the cell complex (`sheet/complex_route.rs`, sheets as laminae:
  `partition/lamina_part.rs`), falling back to the planar split or
  imprint-and-trim path with a `PartitionFallback sheet` shadow line (a
  cut flat by a sheet only nearly flat is a `SheetFlattened` record, with
  how far off its plane the sheet lay);
  `boolean()` still declines sheets. A sheet's free edge is canonical:
  a lone fin (its radial ring links null, `BRep::is_free_edge`), the
  survivor the edge's canonical half-edge with the curve run its way.
  The lamina view the complex reads mirrors each free edge with a
  twin on the same face, which on a periodic face reads as a seam: the
  view's open edges and lamina operands are passed explicitly
  (`pipeline_view`, `ComplexInput::laminae`), never re-read off it.
  The constructors' two-face sheets are converted at entry. OCC
  oracle: `tools/occ-oracle/occ_sheet.py`.
- **Wire booleans and contacts** — `boolean_with_wire` cuts a wire
  body where its curves cross the solid's faces and keeps pieces by
  midpoint (∩ keeps inside and on-face pieces, − the outside, solid −
  wire is the solid, ∪ a mixed body); on-face pieces are tested by
  face distance first, because `point_in_solid` calls a point on
  a face outside. A partition `Interface` carries `patch`, the shared
  surface as a one-face sheet: region extraction merges co-surfacial
  faces, so `faces` may reach past the patch, and contact or bonded
  areas are measured on `patch`. Assembly interference reports a
  touching pair's extent and area when asked (`contact_area`, off by
  default: a partition per touching pair).
- **STEP non-manifold bodies** — a `CLOSED_SHELL` that touches itself
  (a contact edge with four face uses, or a vertex two closed sets of
  faces share) imports as separate manifold bodies, one per piece, each
  with its own copies of the contact edges and vertices
  (`popkern-io/src/step/mapping/topology/shell_pieces.rs`,
  `import_general::separate_touching_pieces`; healing welds vertices
  within a piece only).
  The pieces are the face sets joined through two-use edges; a piece
  using an edge four times and odd uses (an internal face) decline
  under the default option, and under `StepNonManifold::General` import
  face by face, glued into one general body whose enclosed cells
  become its solids (`BRep::fill_enclosed_cells`: a closed piece of
  positive signed volume a solid when it holds a back side, else a
  bounded void; a negative piece an inner shell of the smallest cell
  containing it by winding number, `BRep::winding_about`; PK-1070,
  PK-1071). Pieces touching without sharing entities (cavities touching
  along an edge, PK-1072) glue where they coincide
  (`BRep::glue_coincident`) under the same option. Fixtures
  are OCC-written (`tools/occ-oracle/occ_write_nonmanifold.py`).
- **Tangency and contacts (PK-1123..1130)** — where two surfaces
  touch without crossing, `contact_classify` reads the relative
  curvature `D = II₁ − II₂` in one tangent frame (a touch, a crossing
  with its branch directions, a tangent curve, or `Undecided`, an
  eigenvalue under `2ε/L²` decided by the gap on a ring), and
  `intersect_surfaces_typed` reports `contacts` beside the unchanged
  curves (`contact_discovery`: critical points of the signed gap,
  seeded from both surfaces and merged by place, so either order finds
  the same contacts; at a chart's pole the normal and bending are read
  just beside it, and the ring is no wider than a quarter of either
  surface's sharpest radius there, PK-1179). An
  arm meeting a touch emits no curve, as every arm does: contacts are
  typed beside. A boolean whose operands meet in no curve is classified
  by its touches (W3d, `operation_contact_sides.rs`: each tangent
  point's side, the contact classifier's, with the faces' material
  sides, says apart, A in B or B in A), probes off the other body's
  boundary confirming: probes contradicting the touches decline
  `BoolError::RelationUndecided` (a `ContactSidesContradicted` shadow
  line), probes that disagree leave the touches to decide
  (`ContactSidesDecided`), and without a touch read the probes decide
  alone and decline undecided as before. The ray classifier boxes a
  NURBS face over its whole chart by its control net's hull and reads
  a hit past a closed chart's seam a period over
  (`classify_ray_chart_window.rs`): the grid-sampled box and the
  skipped seam hit voted points inside NURBS balls and revolved
  bodies outside. Records meeting inside one
  another on a face are split there (`tolerance_zone/meetings.rs`),
  the one rule for records of one face pair passing within the
  tolerance (the vertex table's old branch rule is retired). A key
  runs its span's way by its ends when open and its leaving tangent
  when closed
  (`assemble_span_unify::runs_same_way`: a closed span's ends are one
  node). Touches of an edge with a face land on the root of `C′ · N`,
  not a minimum of distance values (`surface_curve_touch.rs`). Exact
  arms: sphere × sphere, sphere × coaxial cone, cones sharing an apex,
  and a NURBS surface of revolution (either parameter the angle,
  clamped or periodic form) × a coaxial plane, cylinder, cone or
  sphere (`revolved_nurbs.rs`). Manifoldness has one authority,
  `BRep::vertex_neighbourhood(s)` / `edge_neighbourhood` (a face
  meeting a vertex twice round one fan is a pinch use, still a
  manifold; the boolean's pinched-vertex test is its client;
  `imprint_edge` from a pinch vertex splices into the wedge the curve
  enters, read off chords since a tangency pinch's wedges are cusps,
  and declines when no single wedge holds it); fillets,
  chamfers at a pinch vertex, shells, offsets and thickens decline
  `CoreError::PinchUse` before building. Separate shells touching are
  found by alternating projection between face surfaces, as critical
  points of the signed gap where projection stalls at a tangent touch
  (`find_surface_contacts` over each face's window, a face closed round
  a seam spanning its period whole), and by each edge walked against
  the other face (`postprocess/shell_contact*.rs`: an edge resting on a
  face is a contact); one shell touching itself, two faces sharing no
  vertex meeting, by the same search over pairs no bound clears
  (`postprocess/self_contact.rs`, PK-1155: a ball on a box's edge or
  face inside a union kept one shell; NURBS faces held by their trim's
  Bézier patches cut to its uv box, subdivided where near, edges
  proved apart from the other face not walked; planes, cylinders and
  tori whose normals cannot be parallel cleared by their edges (a torus
  face read on its own closed-form box), a cylinder and a NURBS face
  none of whose normals is across the axis searched by their edges
  alone (PK-1175), planar faces of
  segments by their exact gap, faces on one surface by their edges).
  A boolean's contacts are construction's (W3e): its touches on no
  record marked on a reading copy and read from the topology
  (`zero_thickness_contacts`: anything coincident glued, then
  `BRep::contacts` of the glued body; no coincident-copy test decides
  whether to look, W5; where the glue declines the copies are reported,
  a `CoincidentGlueDeclined` line), the partition's carried per body pair
  (`touches_on_no_record`); the two searches only validate a
  contact-free result, run where shadow lines are written
  (`validate_no_missed_contact`, a `MissedContact` line). Piece
  serving decides whether split pieces touch by the contacts carried
  beside the body (`split_serve::Pieces`); the split acceptance's
  touch-with-area test stays as validation. A general operand taken
  apart into pieces brings its own contacts as touches
  (`general::held_contacts`; the N-ary fold carries each step's
  contacts that still lie on its result). STEP healing welds a vertex
  loop's vertex only within its face's piece.
  A record its faces are tangent along (`contact_curves::
  is_contact_curve`) bounds no region: in every boolean, two-operand
  and the partition's pairs alike, it leaves the arrangement and goes
  to the contact reading as a curve; beside crossing records, those the
  contact classifier reads tangent along a curve at their middle
  (`contact_curves::beside_crossings`; `tangent_records_beside_crossings.rs`:
  a rod along a stepped block's top running into the step), a short
  record inside a point touch's band staying in the arrangement; the
  general glue imprints a curve only where the reading found the
  result touches.
  `tangent_record_consumers.rs` puts line, circle and point contact
  bodies through validation, the general mesher, region measures,
  STEP both ways and a boolean (W3.8). `glue_touching` gives an
  edge resting on a face, of another piece or its own, a vertex at the
  root of `C′ · N` (`touch_points.rs`). A closed edge's fins leave
  its vertex at opposite ends: fans and `contacts()` read them by sense
  (`BRep::ring_use_at`), as the neighbourhood walk does. Naming scheme 6 (PK-1160): an edgeless contact (a
  vertex loop) is `RoleCategory::Contact`, named by the faces it lies
  on; a general two-operand boolean is named after its glue; a face
  lying on several operand faces is confirmed on each at a second
  point (one point cannot tell a coincidence from a touch). A shell whose result
  touches itself (a wall closed exactly) declines
  `ShellError::SelfContact` (`popkern-shell/src/self_contact.rs`,
  tangent contacts of faces sharing no vertex); under
  `ShellOptions::with_non_manifold(General)` it serves one general
  body glued along the contact (`glue_touching` also glues a piece
  touching itself). A draft whose drafted faces meet across a strip
  face serves their ridge (`popkern-draft/src/ridge.rs`: the strip's
  short edges contracted, the strip merged into a side, the draft run
  again; `DraftWarning::FaceConsumedToRidge`); another consumed face
  declines `DraftError::FaceConsumed`. The linear tolerance is the
  resolution (PK-1131): within it is inclusive with a rounding
  allowance (`Tolerance::within_linear`, `linear_reach`), everywhere
  two things are decided one place. An operand or a result thinner
  than it everywhere has no inside (the other operand or empty), a
  union closes a gap at or under it between facing faces (an N-ary
  selection too, wherever it keeps both sides), and a merge flattens a
  step at or under it between faces facing one way; each is recorded
  as a `popkern_bool::sub_tolerance::SubToleranceFeature` (history and
  Part report it as a warning). Vertex identity reads the same
  tolerance (PK-1165): an operand vertex or an edge-face hit has half
  the linear reach as its radius (two are one place within the
  tolerance), a record end its faces' tolerances plus its fit
  deviation, a candidate joins the nearest compatible vertex, and the
  graph's snap and the assembler's coincident-span band are the reach
  (a record's band plus its fit deviation). An entity's own tolerance
  widens it only past the reach (PK-1180; a boolean stamps nothing it
  did not touch, a stored body of a coarser tolerance loading with
  its defaults made explicit, `BRep::stamp_defaults_at`); a
  candidate lies on a record's interior, and two records meet, within
  the reach plus the records' fit deviation.
  Two curves passing within the tolerance meet where they run parallel
  in their stretch within it, else where they come nearest (a shallow
  crossing), never at the stretch's middle or a minimum of a flat
  distance; a pass running into an open record's end is that end's
  vertex, into a closed one's closure the closure
  (`tolerance_zone/meetings_foot.rs` `pass_place`, `parallel_point`;
  PK-1181, PK-1182); a re-anchored edge end re-authors its
  curve as densely as it needs (`postprocess/junction_reconcile.rs`);
  a glued vertex keeps the glued-away one's tolerance; a recorded
  vertex reach carries the reach's rounding allowance; and a declined
  partition answers as its pairwise fold does (PK-1183).
  Circle, arc and ellipse boxes are exact, never sampled (a sampled
  rim box missed its extreme and the hole filter kept a piece in the
  hole, `geometry/analytic_curve_box.rs`). A decided vertex records how far
  its edges' ends lie from it, up to its group's grown tolerance
  (`cellular/vertex_reach.rs`); a chart walk's projection continues
  through a fast sweep (a ring round a sphere's pole turning a period
  within its distance from it) in steps of at most a quarter period
  (`merge/walk/chart_embedding_follow.rs`, PK-1184); a projected
  pcurve that uniform doubling cannot follow (a ring sweeping a pole's
  longitude within its distance from it) is refined where its image
  strays (`topology/pcurve_projection_fit.rs`), the mesher splits an
  edge's sample step that turns a sphere's or cone's chart past a
  quarter period, read from the curve's own points
  (`boundary_first_pole_sweep.rs`), and the measuring quadrature reads
  a corner as its pole row only where it stands for it (a pole to
  rounding, or a face vertex at the pole within its tolerance;
  `body_quadrature_singular.rs`; PK-1178); the projected pcurve's local
  refinement also runs on a chart with a singular row
  (`geometry/chart/singularity.rs`), splits the intervals straying
  within a tenth of the worst and waits while one still turns past a
  quarter period; a seam's border window carries the reach measured
  in space where the chart is stretched beside a pole
  (`merge/walk/chart_seam_reach.rs`), a run end its next sample turns
  between a quarter and three quarters of a period clusters by its own
  u, and of balanced floating-component placements the walk keeps the
  one inside the seam's window (`chart_branch_float.rs`; PK-1185); two
  faces sharing a vertex face each other by their unit normals (the
  chart normal is scaled by the chart's speed), a touch found beside the
  shared vertex is its own only where the gap does not keep falling
  toward the vertex (`postprocess/self_contact_facing.rs`), a stored
  trim ring whose seam copies lie on one chart line does not set σ
  (`chart_ring_sigma.rs`), and runs leaving one pole node start at one
  point for the duplicate-cover test (PK-1187); volumes and areas are
  integrated over the trims, the measuring mesh giving only signs: a
  sphere, cylinder, cone or torus face's divergence term from its area and
  its loops' vector area (`body_quadrature_analytic.rs`, PK-1186,
  PK-1455), a NURBS face's area and term as boundary integrals
  (`face_green_nurbs.rs`, PK-1455; the mesh quadrature stands where its
  trims do not bound a chart region: a chart closed both ways, a missing
  pcurve, an area not the mesh's); a mesh ring passing
  beside a sphere's pole within a twentieth of the chord height charts
  its samples within half the chord height of the pole at the pole, so
  the pole row's run meets the curve past its turn
  (`boundary_first_unwrap.rs`, PK-1188); and the
  partition's selection answers
  contacts as a two-operand result does (`operation::answer_contacts`:
  three records touching pairwise at a point pinch the space outside). Tolerance tests on edges
  are lengths, never parameter fractions, and a trim test's boundary
  band (ten tolerances) is not "on the face": contacts confirm it in
  space (`point_near_face_boundary`).
  `boolean_with_diagnostics` reports where the operands touch
  (`BoolDiagnostics::contacts`, each `OperandContact` classified);
  a declined vertex resolution's candidates, record meetings among
  them, dump under `POPKERN_COMPLEX_ARTIFACT`. Corpora:
  `popkern-examples/tests/tangency_corpus.rs` (placements, scales,
  self-turns, per policy, closed forms) and
  `popkern-rhai/tests/tangency_bench_scripts.rs`; both ratchet (a gate
  must pass, a target that starts passing must be promoted);
  `pinch_use_consumers.rs` puts a pinch use through every consumer.
- **Fillet overflow (PK-1189)** — two fillets of one operation on
  vertex-disjoint edges of a support face whose strips meet there
  (`overlap_strip_interference`, measured point to curve, never sample
  to sample): parallel cylinders trim to their seam (PK-159); a concave
  strip running into a convex one's band rolls over it, its ball keeping
  its other support and rolling onto the convex strip where the face
  ends (`construct/strip_overflow.rs`: exact sections solved in the
  rolling strip's own section planes, doubled until the skin meets them
  within a quarter of the tolerance; `strip_overflow_surgery.rs` splices
  it with Euler operators after the pcurve repairs). With G2 rounds the
  overflow takes G2 sections, read against the face at its ends (the
  strip's own there) and the convex strip beyond, the strip's curvature
  ramped in over a fifth of it, recorded as `ContinuityDowngraded` (the
  support is only G1 where face and strip meet; PK-1192). Anything else
  declines `FilletInterference`. A
  hole a split crosses goes to the side holding most of it
  (`rehome_inner_loops_after_split` votes over points round it), and a
  closed edge splits where asked (`split_edge_at_point` reads its
  curve's direction as `split_edge` does). A corner sphere's centre steps
  along the fillets' own (orthogonal) axes, never the global ones (a
  turned boss plate's rounds declined, PK-1191). `body_volume`
  integrates Gregory caps like every curved face, oriented by the mesh:
  a separate path signed faces by their `orientation` flag, which is a
  winding contract, not a material side (G2 bodies read 42% low,
  PK-1193).
- **Chamfer sides on a curved face (PK-1190)** — a chamfer on a
  curved face offsets each station along the chart normal × the curve
  tangent with one sign measured against the face's trim
  (`InteriorHint::ChartSigned`): the boundary centroid read a shallow
  cone's bore wrong at half its stations.
- **brep-bench fixes (PK-1194..1221)** — `m.sheet_nurbs(net, #{degree,
  weights, knots})` makes a B-spline surface from its control net:
  open, the one-face sheet (its boundary edges the exact iso-curves with
  iso-line pcurves, lone fins; a solid is split by it and the piece kept);
  closed round u, the solid it bounds with flat discs at its rims; with
  both v rows collapsed, the ball on the core sphere's topology
  (`replay_primitive_nurbs*.rs`). A partition with a lamina removes the
  graph's collinear duplicates (a sheet's records run along its free
  edges), and the edge-in-face recovery reads a lone fin's far end from
  its loop and replaces the solver's partial copies along the edge.
  `b.delete_faces(faces)` deletes rounds, bevels, countersinks and corner
  balls (`replay_delete_faces*.rs`: the corner region to the face's
  chord, extruded or revolved, added for a convex blend and taken away
  for a concave one, decided by the face's outward normal toward the
  corner); `b.offset_faces(faces, d)` moves flat faces and hole walls
  whose neighbours stand square to them. Sweeps and pipes double their
  frames until the skin holds the profile at every midpoint within the
  linear tolerance (`surface/sweep_refine.rs`); a closed loft faces out
  of its volume (`topology/outward.rs`); a chamfer's foot on a curved face
  is the chord point square to the edge (`chamfer_chord_point.rs`);
  `retire_faces_to_boundary` retires a face's hole loops too; draft turns
  a cylinder along the pull into a cone narrowing along it for a boss,
  recomputes a drafted plane's tangent ruling on that cone and the
  ellipse it cuts from a cylinder, and slides a vertex along an undrafted
  line edge (`recompute/edge_ellipse.rs`, `vertex.rs`). A plane meets a
  NURBS surface whose control rows stand level above it in exact
  iso-curves (`iso_level_plane.rs`), and the vertex table's face path
  reads a clamped closed NURBS chart's period (`geometric_chart_periods`),
  so an ellipsoid cut square to its axis serves. A ball face whose seam a
  dimple split keeps its seam sides a period apart across the pole
  (`loop_chart_continuity`, PK-1194). Two convex sections of different
  side counts in parallel planes loft to their hull (`hull_loft*.rs`). A
  uniform inward shell of a convex body the skin path declines is the
  body less its cavity, the intersection of the kept faces' offset
  regions (`convex_cavity.rs`, a `ConvexCavity` warning); rim vertices
  finish by Newton where surfaces meet shallowly and reseed inside the
  opening where they meet square; a wall's verticals on a sphere are arcs;
  a torus cut through its axis gives meridian rims. A NURBS ball offsets
  exactly by its net's homothety (`offset/nurbs_sphere.rs`). A chamfer
  closes a corner where three or more bevels meet flat by default
  (`replay_chamfer_corner.rs`), `corner: "apex"` running the planes on;
  trees saved before the choice replay as the apex. Deleting a convex
  body's blends all together intersects its kept faces' regions
  (`popkern_shell::extend_convex_faces`), and `offset_faces` on one face
  carries the rounds blending it (deleted, moved, rounded again,
  `replay_carry_rounds.rs`). The cellular assembly leaves a fragment's
  pcurve to the projection recompute when neither graph half lies on its
  face, rather than lending another face's chart (PK-1211).
- **Tolerance contract (PK-1382)** — an entity's tolerance is its
  allowed inconsistency with its stored neighbours: a vertex's ball
  holds each edge end and that edge's tube (|end − v| + t_e ≤ t_v, t_e
  counting only a stamp past the reach: an unstamped edge is precise), an
  edge's tube its distance to each fin image (vertex ≥ edge); faces
  carry none (`docs/decisions/2026-12-09-tolerance-ordering.md`).
  `None` reads the kernel's resolution (a body has none of its own). One measure
  (`topology/tolerance_measure.rs`: fin deviation, the larger one-sided
  point-set distance between the curve and the fin's image, screened at
  matched fractions at least two per knot span of the curve or pcurve
  (`span_stations`: a hook inside a dense fit's span was missed) and
  offset by a golden phase so stations never sit on a fit's nodes,
  projected past the reach; candidates found by scanning both end
  brackets (sub-stations halving toward the end: a re-anchored end's
  hook) and two stations either side of the 32 highest station
  maxima, ranked by the function itself and the best two refined, only
  above a quarter of the reach (golden section alone took a side bump
  beside a spike), a fin already past it scanned to a sixteenth, and a
  point-set refinement held under the matched distance refined over the
  same bracket (golden section padded a function jumping between
  nearest-point basins);
  the fins found by walking the edge's ring, `edge_fins`; end gaps) and
  one writer (`topology/tolerance_policy*`:
  producers report what they touched in `Touched`, `settle_tolerances`
  stamps; `structural_tolerance_writers` forbids writes elsewhere). An
  operation stamps nothing it did not touch; a stored body of a coarser
  tolerance loads with its defaults explicit
  (`stamp_defaults_at`); a boolean's carried edges are compared with
  their operand sources once where the assembly finishes
  (`Carried::mark_finished`, `BRep::edge_equals`: curve, ends, fin
  pcurves on the same surfaces) and every later write is read from the
  edit journal (`Carried::unchanged`), never guessed from trims; a
  producer editing a clone in place settles `Touched::since(mark)`; a fin straying past the ceiling is re-projected (improve or
  revert), a seam unwrap kept only where it cures the fin
  (`tolerance_policy_rebuild.rs`: an improved but still straying lift
  dragged a seam use onto the wrong side); past the ceiling a producer
  may admit growth within its own
  bound (`Touched::growth_bound`: a blend's is ten ceilings, else the
  body's size bound), else the result declines; a similarity scales stamps
  (`scale_tolerances`); a body stored before the contract settles on
  load (`tolerance_contract`, `POPKERN_TRACE=tolerance-load`). `validate()`
  refuses an edge wider than an end vertex; `BRep::tolerance_census`
  counts how a body stands, its 1024-station audit gating on readings
  past an edge's stamp (`audit_past_stamp`, as ACIS and Parasolid check
  geometry against the stored tolerance; excesses over the measure are
  reported) (`CORPUS_CENSUS=1` on the corpus replay,
  `STEP_CENSUS=<file>` on the STEP corpus example). Coincidence reads
  radii by sum (`coincidence_reading.rs`: an own tolerance past the
  reach, else half the reach). STEP export declares an uncertainty
  covering its stamps within ten linear tolerances and reports the rest
  (`export_step_with_report`); import keeps the file's, and re-measures
  stamps from geometry, so a round trip keeps each within 2x
  (`step_tolerance_roundtrip` example over the CAx-IF corpus).
- **Edit journal (PK-1394)** — a fin's pcurve or origin, an edge's
  curve, a vertex's position and a face's surface are written only
  through the journal (`topology/edit_journal.rs`: `set_fin_pcurve`,
  `set_fin_origin`, `set_edge_curve`, `set_vertex_position`,
  `set_face_surface`, the `edit_*` closures, or the stamped accessors
  `fin_mut`, `edge_mut`, `vertex_mut`, `face_mut`; face-use pcurves
  through their storage methods). Stamps sit in side tables on the body
  (not serialized; a clone keeps them, a fresh body has its own id), and
  `journal_mark` / `changes_since` read what changed after a mark
  (`Changes::edges`: new edges or fins, written curves or pcurves, moved
  or new ends, fins on faces whose surface was written or that are new).
  `structural_geometry_writers` forbids raw writes (indexed, `get_mut`
  chains, bindings from raw mutable access); in debug builds a mark keeps
  the values and `changes_since` panics on a value changed without a
  stamp (`Mechanism::EditJournalShadow`). Reads stay plain field reads.
- **Where entities came from (PK-1426, PK-1441)** — a body's tables
  (`topology/entity_table.rs`, `EntityTable`) lend out nothing for writing:
  outside core a body is changed through its own functions
  (`entity_writes.rs`, the journal's setters, the Euler operators). A
  direct write compiles only in tests (the `negative-controls` feature),
  so `cargo check --workspace`, without test targets, is the check that
  holds it (a step of `--full`; `structural_entity_tables`). Each body
  has an identity, and each face, edge and vertex an `Origin`
  (`topology/entity_history.rs`): `Piece` of these entities of the
  operands, `From` these (new, because of them), `Between` its
  neighbours (an edge or vertex by default), `New`, or `Unstated` (a new
  face until someone says). An operation in place starts with
  `begin_history`; it says `split_from`, `merge_into`, `made_from`,
  `taken_from` (copied from an operand) or `set_origin`, the last
  statement standing; one made of steps joins them with
  `follow_history(&step)`. A surviving handle proves nothing: a joined
  face is a piece of both, and a face given a different surface is
  unstated again. `history_of(&operands)` is the one reading, and lists
  what is unstated.
- **Names come from the history (PK-1426)** — one function names what a
  feature made of bodies it was given, `name_from_history`
  (`naming_from_history.rs`), called in one place (`replay_name_result.rs`)
  after the operation; operations take no naming argument. A whole entity
  keeps its name, a piece is `Modified`, one made from others `Generated`,
  an edge between faces their `Intersection`, a vertex between edges their
  `Junction`; what the history can't tell apart is numbered by its
  surroundings, then its facing, then its place (`naming_ties.rs`). What a
  feature draws (sketch, extrude, primitive, fastener) it names by role. A
  feature says what its result is made of (`MadeOf`,
  `replay_history.rs`). This is scheme 9; documents saved under 1 to 8
  keep their names through the `*_by_matching` entries
  (`earlier_naming_schemes.rs`), which nothing new may call. A name spells
  the ids of its ancestors, so pool order must not depend on storage
  order. Each account is held to the geometry where decisions are logged
  (`popkern_bool::check_history`: `HistoryDisagreement`, "not on" for a
  source the piece does not lie on, "not said a piece of" for one left
  out); an entity with no account is `HistoryUnstated`. Read both over the
  whole suite, not a corpus sample alone: that has hardly any blends. A
  stage that joins scraps into a face, or builds on the handle of an edge
  it replaces, must say what the survivor is (`blend_origins.rs`), and a
  face's origin is said after its surface is set. Pieces served apart are
  bodies of their own (`BRep::set_apart`).
- **Numbers that carry their doubt (PK-1427)** — `popkern_math::interval`
  is the one interval type (every step rounded outward;
  `structural_one_interval`), and a measure no point was read for is a
  state, never a gap of zero. Equations of degree 1 to 4 are solved by
  `popkern_math::roots::real_roots`: interval coefficients over a window,
  brackets proved to hold one root or a cluster of up to so many, never a
  claimed double root. A line past a round section and two circles are
  half a chord, `sqrt((r - h)(r + h))` (`LinePastRound`, `LinePastCone`,
  `half_chord`, `circles_meet`), never a discriminant: that is an area,
  and it keeps no digits at a touch. The caller judges a touch by distance
  (`Tolerance::tangency_band`, `linear_reach`).
  `root_solver_register.txt` lists what else takes such a square root and
  `structural_one_root_solver` refuses a new solver written in place. A
  length, angle or area against its limit is a close call
  (`geometry/close_call.rs`): the ladder plain floats with a bound made
  from the terms' sizes, `popkern_math::exact` for stored numbers (a tie
  is a tie), intervals for a value that already carries an error, then
  `UndecidedReason::WithinRounding`. A caller that acts on a sure answer
  only writes `== Answer::Known(true)` and has a `known_only` row in
  `undecided_audit.txt`. `conic_kind` is the one place a plane's cut of a
  cone is named. `bit_table.txt` holds all of it to the same bits natively
  and in wasm. Splitting a curve within rounding of a knot snaps to it.
- **Mini hardening (PK-1397..1402)** — a march ends at a tangent crossing
  without its step past it (`marching_crossing.rs` `drop_overshoot`) and
  without a step back within it (`marching_helpers::without_back_steps`:
  two turns in a row; one is a thin loop's end). The branch queue ends
  only because a marched seed is consumed
  (`surface_surface_consumed::consume_march`); a pass that drops samples
  must keep that. An overlap the contact search finds is met only by a
  curve through its loop, else its loop samples are marched, on analytic
  pairs too (`surface_surface_typed::unmet_overlap_seeds`). A point known to lie on a
  surface is projected with `project_point_on_surface` (a cold free-form
  projection can stop at a seam or on the next turn).
- **Results that must pinch, and corners on the ball (PK-1395, 1396,
  1408, 1409)** — two faces tangent where their surfaces cross make a
  result pinch, known from the operands alone (popkern-bool
  `operation_tangent_pinch.rs`): the differences where their outward
  normals agree, the union and the common where they oppose, and only
  where all four wedges come a tolerance apart before an edge ends them.
  A body served with no contact there lost an arm of the crossing and
  declines `NonManifoldResult` naming it, under every policy
  (`Mechanism::TangentPinches`, a `TangentPinchUnmet` shadow line). An
  edge resting on a face inside its span is a touch on a record or off
  (`table.rs` `isolated_contacts`). The validator reads both images of an
  intersection curve's sample at one place (`same_place`). A corner all
  of whose edges carry one radius closes on the rolling ball whatever its
  valence (`rolling_ball_opening.rs`: the balls at rest and the ridges
  between them, from the face planes moved in; `construct/
  rolling_ball_opening_fill.rs` carves and fills them): the first choice
  under `corner_cap: "rolling_ball"`, and under `auto` with a G1 request
  the rung after the KP20 cap and before any fitted cap, which cut oblique
  corners back twice as far. A ball's chart axis keeps both poles clear of
  its patch. A whole ball or ring torus bounded by no edge gets its
  chart's seams (`BRep::seam_whole_face`); STEP import calls it, since
  writers bound one by a `VERTEX_LOOP` alone. Every imported loop is then made
  chart-continuous (`normalize_loop_chart_continuity`, whole periods,
  recorded): a seam whose ends are one vertex reads both its file pcurves
  alike, and OCC's torus (two seams through one vertex) imported with no
  chart area (PK-1413).
- **Screw drives, and records that run with their pcurves (PK-1414)** —
  `popkern_fastener::drive` cuts the recess of 14 drive styles into any
  surface (`drive_recess`, placed by an axis or by `drive_axis_on_face`:
  the face's middle or the point nearest one given, the side the material
  is on read by classification). Cross points are built as ISO 8764-1
  draws them: a coned blank less straight flutes whose section stands
  square to a root tilted off the axis (Pozidriv's root and flanks tilt
  apart, so its flute is the common part of two prisms). Only styles with
  a published size table have designations; the rest take dimensions. A
  bit whose top lies in material, or a cut that adds no face, declines
  `DrivePlacement`. Screw heads carry drives (`popkern_fastener::heads`,
  PK-1416): hex, socket, countersunk, pan (ISO 14583) and button
  (ISO 7380-1) heads take their standard drive, none, or any drive, the
  recess cut into the head before the shank joins it, the shank's top in
  the middle of the web under the floor; `Feature::Fastener`'s `drive:
  None` keeps the older heads' geometry. An intersection record is co-parameterised: one
  parameter is one point of its 3D curve and both pcurves, since trims
  clip in the charts and place the piece in space by parameter. A chart
  row paired with the rational circle must be fitted (`fit_chart_uv_curve`),
  never a straight line at even speed: the coaxial cylinder x ball,
  cylinder x cone and cone x ball arms did that, right for whole circles
  and 0.03-0.1 off for arcs (`circle_records_tests.rs` holds every coaxial
  arm to it). A closed march once round a periodic axis is cut at the seam
  and rejoined (`winds_round_axis`), so its pcurve has no period jump. A
  periodic-form ring is clamped before an arc through its closure is
  spliced (`NurbsCurve::clamped`).
- **Holes name their results, and blend repairs keep to their own faces
  (PK-1415)** — `tapped_hole` / `clearance_hole` say what a hole's result
  is of the body and every tool they subtracted, so later features
  pick its faces and edges. A blend's post-pipeline repairs that read the
  whole body (`surface_fix::correct_face_surfaces`, `sliver_absorb`) skip
  faces it left as they were in its input (`construct/untouched_faces.rs`:
  same handle, surface and fins): a fillet on a block's top edge gave a
  tapped hole's thread runout faces the bore's cylinder and merged them
  into it. A surface-fit score is a distance question and uses
  `project_point_to_uv_multisheet`: the construction projector lands a
  turn away on a coiled thread wall.
- **Loops over a pole, and rings without a seam (PK-1468..1470)** — trims
  that reach a chart's singular row at one longitude and leave it at another
  do not say which way round the loop goes; the face's flag does (a flagged
  face lies left of its loop). `geometry::chart::leaps` is the one place that
  decides it: whoever unwraps a loop's trims asks `BRep::loop_trims_run_on`
  first, and STEP import stands such loops on their side
  (`turn_loops_to_their_side`). A face bounded by rings alone gets its seam at
  import (`BRep::seam_ring_face`), where each ring is cut once and nowhere
  else touches the seam's line.
- **Metres at one resolution (FD3, PK-1423)** — the kernel works in
  metres at a fixed linear resolution, `popkern_core::resolution::LINEAR`
  = 1e-8 m (Parasolid's model); everything reads it through
  `resolution::linear()`, never a literal (`structural_resolution_authority`,
  `structural_bare_thresholds`). Constants tuned at the old 1e-6 scale by
  `tuned_scale()` (`TUNED_AT`); `resolution::with_scale(k, ..)` scales
  the resolution by 2^k for a covariance probe (tests only). Documents
  carry a unit, millimetres by default (`Unit::to_si` is the conversion
  in), and readouts, exports and displays are in the document's unit;
  STEP imports to metres whole. An absolute length constant shows as
  a part that behaves differently at another size: a corner blend's
  matching bands scale with the corner (popkern-blend `corner_bands.rs`,
  `corner_cap_scale.rs`), perf tests build centimetre parts (`PART`). `.pkn` v6 stores metres; older
  documents scale their raw lengths 1e-3 on load and the report says
  so. A body reaching past
  `SIZE_BOX_HALF` (500 m either side of the origin) is refused by every
  operand gate and result (`BRep::require_size_box`,
  `ValidationError::OutsideSizeBox`, the first check of every profile;
  `BRep::extent_box` boxes each curve over its edge's own window); a test
  whose point is a larger part runs under `resolution::with_scale`, whose
  box scales with it (`Scene::box_exponent`). An entity looser than the
  resolution says so in its stamp: `BRep::tolerant_entities` lists them
  with what each needs, `BRep::retract_tolerances` lowers each to that. The analysis
  adapter is the one crossing into millimetres (`MM_PER_KERNEL_UNIT`,
  popkern-analysis-brep): callers hand it metre bodies. Display meshes
  take their chord from the document's unit
  (`Model::display_tessellation`) or, for a body alone, its extent
  (`TessellationOptions::display_of`); measures take theirs from the
  body's or face's extent, never an absolute length. A scene that differs between
  `CORPUS_SCALE_EXP` (scene and resolution scaled) and unscaled is an
  absolute length constant; `CORPUS_SIZE_EXP` scales the scene alone (a
  part at another size, the resolution fixed). Design and log:
  `docs/architecture/fixed-resolution.md` (local).
- **`no_file_exceeds_500_lines`** — structural test enforced. When adding code, check `wc -l` before committing. Extract tests to `*_tests.rs` files with `#[path]` attribute if needed.

## Local Checks

- `tools/quality-check.sh [--fast|--full|--physics]` — shared quality gate
- `tools/check-semantic-names.sh` — flags planning labels in long-lived code
- `tools/health-check.sh [--pre-commit]` — health metrics and line budgets

## Task Classification (Adaptive Rigor)

Scale process to the blast radius of a change.

| Signal | Rigor | Process |
|--------|-------|---------|
| Bug fix, single file | Light | Fix, test, commit |
| Refactor within one crate | Medium | Check cross-crate impact, run full test suite |
| New public API surface | Heavy | Design review first, write a usage example, then implement |
| New crate or cross-crate change | Full | Design doc, implementation plan, staged commits |
| Any change to `popkern-core` public types | Full | Most other crates depend on it: grep for cross-crate impact |

**Escalation triggers** (bump rigor up one level):
- Change touches more than 3 files across 2+ crates
- Change modifies a public trait or error type
- Change affects serialization, tolerance handling, or Euler operators
- You're unsure which level applies

Every new public API should be designed with an eventual GUI in mind:
selectable inputs, a feasibility precheck, structured failure reasons.

**Design docs** (Heavy/Full) should cover: problem and user-visible goal;
relevant existing code; invariants and validity model; data model and API
shape; algorithms and fallback/repair paths; degenerate and adversarial
cases; error/diagnostic behavior; performance expectations; tests,
fixtures and acceptance criteria; migration or integration plan.
Remaining uncertainty is labeled as exploration with its own acceptance
criteria.

## Work Classification

Before substantial edits, state which of three a change is:

1. **Implementation path** — intended to be accepted code because it satisfies
   the commercial-grade standard.
2. **Diagnostic probe** — temporary exploration to learn facts. Must be gated
   or isolated, measured, and have its findings promoted into structured
   diagnostics, classifications, or repair facts. Removed unless promoted
   through the implementation standard.
3. **Temporary containment** — bounded mitigation that preserves correctness or
   fallback behavior while a stronger solution is pending. Must be recorded
   with a follow-up issue naming the commercial-grade replacement.

Do not pursue shortcuts framed as implementation.

## Hard Kernel Work

For hard kernel gates, work in stages. Record the baseline, current
metric, target gate, and next invariant. Make one layer true by
construction before advancing: topology ownership, G0 identity, G1 field
agreement, G2 rows, then determinism if results vary. Instrument before
broadening construction logic. A failed iteration only counts as progress
when it records the numeric delta, worst sample or handle, rejected
hypothesis, and next mechanism. When local repairs plateau, stop tuning
and revise the design before building the next structural substrate.

## Finishing Planned Work

A foundation closed early is reopened later at a higher cost. These rules
exist because the tangency foundations were once declared finished with
two planned mechanisms dropped for want of a failing case in a hand-picked
corpus, and a recurring geometric class (chart poles and seams) fixed one
consumer at a time.

- **A design's stage exits define done.** A stage closes only when its exit
  is met as written, or when the design records an amendment the user
  approved: what changed, the evidence, and the condition that would
  reopen it. "Met by different means" is an amendment.
- **"No case needs it" is not a reason to drop or defer.** A curated corpus
  passing shows only that its cases pass. Before a planned mechanism is
  dropped, run a generated adversarial corpus over its configuration space
  (every relevant surface pair, random placements, scales, seam and pole
  positions, near-miss offsets), write the result into the design, and
  let the user decide.
- **The design and its implementation log are the source of truth,**
  updated in the same change as the code. The ledger mirrors them; a task
  closed against a design cites the section it meets.
- **One authority per decision.** Two production paths deciding the same
  question (vertex identity, classification, manifoldness, chart
  behaviour) need a dated plan to become one. A fallback is allowed only as
  an explicit rung that records a shadow line when taken; a migration's
  fallback rung is removed before the migration is declared done.
- **A fallback is a rung in a declared ladder**, or it doesn't go in.
  `popkern_core::ladder!` declares the ways of answering one question,
  best first, as an enum; a `Climb` runs them (`popkern_core::attempt`),
  and every rung asked ends as served, answered, declined, beaten or
  skipped (an attempt dropped without an outcome panics in debug builds).
  The climb goes into the decision log when a rung before the serving one
  declined, was beaten or was dropped; the feature's report names the
  first choice and what served; records of a try that did not serve are
  marked discarded. `tools/structural-tests/ladder_register.txt` lists
  every ladder with its rungs and the tests that reach each one
  (`structural_ladder_register`: a rung no test names fails; the pending
  count only falls). A test reaches a later rung with
  `attempt::with_forced_decline` (`negative-controls`), which acts on
  every thread, so tests in one file that boolean or fillet unforced take
  turns with it. Tries are counted by a `Budget` handed down as a
  parameter, never a clock; spending it is a typed error
  (`AttemptsExhausted`) no outer ladder retries. An N-body boolean's
  pairwise fallback is limited (`PAIRWISE_LIMIT`, at least one fold of
  its bodies).
- **Kinds are dispatched on with a whole `match`**, never one `if` at a
  time: `structural_kind_dispatch` counts, per crate, the places that
  test one variant of a shared kind enum by hand (`if let`, `matches!`,
  `==`, a wildcard arm), and the count only falls
  (`kind_dispatch_baseline.txt`).
- **Recurring classes get a mechanism.** After the third consumer-specific
  fix of one geometric class (a chart pole, a seam, a tangency band), stop
  and design a shared mechanism in the owning crate before the next fix.
- **Behaviour does not depend on environment variables**, except
  diagnostics and observability. An alternative a test must select is a
  typed option: a variant of `popkern_core::mechanism::Mechanism` (the
  mechanism registry), turned off only by `with_disabled` under
  `cfg(test)` or the `negative-controls` feature (each crate's
  dev-dependencies enable it; never public API), and by the corpus
  replay's `CORPUS_DISABLE=<names>` for a census. Each tangency
  mechanism has a control test that fails with it off. The algorithm
  switches were retired in W6.1 (PK-1225): seven deleted, two typed
  (`ComplexPrimary`, `AnalyticTorusIntersection`).
- **Every undecided outcome is registered**
  (`tools/structural-tests/undecided_register.txt`): its trigger, where
  it is permitted, its corpus count, its stronger mechanism and task;
  `structural_undecided_register` ties every `*Undecided` variant to an
  entry, and each is a site of a decision catalogue, emitted as a typed
  record (`popkern_core::decision::emit`) and rendered as an
  `Undecided <name>` shadow line.
- **An undecided answer is an answer.** A question its evidence may not
  decide (rays that disagree, a point as near one end of an edge as the
  other) returns `popkern_core::answer::Answer`, never a guess, and
  never another answer's value ("on the boundary" for "the rays tied").
  The caller asks a stronger test (`or_ask`), passes the unknown on,
  declines with a typed error (`or_decline`), or assumes a value under a
  registered name (`assume`, `assumption_register.txt`): only for a
  choice that cannot change the shape, never a direction, a material side
  or inside/outside. Missing data (a face with no surface) is an error or
  `None`, not an undecided answer. `undecided_audit.txt` lists every
  place in the kernel crates where an unknown can be lost, with why it is
  harmless; `structural_undecided_answers` holds it to the code. No row
  is `open`: a new site needs its reason, and the `fillets` rows go with
  the fillet rebuild (PK-1430).
- **Which way a fin runs its edge's curve** is `BRep::fin_along_curve`
  (`fin_direction.rs`), the one authority: an open edge by its ends, a
  closed one by its convention (the first fin runs the curve, its mate
  back). Never compare a closed edge's ends, nor vote on it from pcurves
  or material sides; a body a producer built the other way is repaired
  where it was built (`repair_canonical_forward`).
- **Whether a body holds a point** is `popkern_bool::classify`'s rays
  (three that agree), and where they disagree or none is conclusive its
  distance from the faces, then its winding number about them
  (`classify_disputed.rs`, `BRep::material_holds_among`: summed over chart
  cells refined toward the point until two sums settle on one whole
  number). "On the boundary" is a measured distance, never a tied vote. A
  dispute is recorded (`RaysDisputed`, `RaysUndecided`); one nothing
  settles (faces that do not close) is `Answer::Undecided`, and a caller
  that cannot ask elsewhere declines `BoolError::MembershipUndecided`.
- **Decisions are typed records** (`popkern_core::decision`, FD1 of the
  foundations-first plan): a hard decision is emitted where it is made
  as a typed detail (one enum per crate, `CoreDecision`, `BoolDecision`);
  a caller collects an operation's with `decision::record`, in every
  build, no environment variable, no state shared between threads.
  Work on another thread runs in `decision::capture` and is placed with
  `extend` in input order (an uncaptured rayon task panics in debug
  builds); every thread hand-off in library code is listed in
  `tools/structural-tests/decision_handoffs.txt`. The kernel never reads
  its records; the shadow file is their rendering. The feature-tree
  replay opens one scope per feature and its report reads the log: a
  fallback taken is a fallback row, a stage declined while the feature
  served a skip, a sub-tolerance feature, an undecided outcome or a cap
  a warning (`FeatureEvidence::record_decisions`; the whole log on
  `FeatureReport::decisions`). `structural_decision_sites` holds the
  catalogues (no site in two, one shadow writer, no process-wide event
  list or `take_*` drain, scopes opened only by crates that report to a
  user, `capture` only at listed hand-offs); a registry rung is a
  `FellBack` site and a registry decline a `Declined` one (checked by
  type in each catalogue's tests). Strings in error enums are a
  per-crate ratchet that only falls (`structural_error_strings`,
  `error_strings_baseline.txt`): carry evidence typed.
- **An acceptance test needs a recorded failing state:** it failed before
  its mechanism existed, or its negative control fails without it.
