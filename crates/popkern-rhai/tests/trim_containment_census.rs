//! PK-792: `BRep::face_uv_trim_containment` agrees with sound
//! tessellation. Every display triangle's centroid, projected into its
//! face's chart, classifies Interior or Boundary on gallery bodies whose
//! faces were measured reading Outside: a rounded box's plane faces
//! (six chords per corner arc left the sliver between chord and arc
//! Outside) and a die's spherical pip, a polar cap whose seam pcurves
//! both sit on one branch (the cap's polygon collapsed to zero area).
//! Centroids project with `face_point_trim_containment` (multi-sheet):
//! on multi-turn helical thread and coil faces the construction
//! projector landed 1551..2806 centroids per body on a neighbouring
//! turn (PK-821).

use popkern_core::validation::FaceUvContainment;

/// The distance from `p` to the nearest of `face`'s edges, read off a
/// dense polyline of each.
fn boundary_distance(
    brep: &popkern_core::topology::BRep,
    face: popkern_core::topology::FaceHandle,
    p: &popkern_core::geometry::Point3,
) -> f64 {
    use popkern_core::geometry::curve::CurveEval;
    const STATIONS: usize = 4096;
    brep.half_edges
        .values()
        .filter(|h| brep.loops.get(h.loop_).is_some_and(|l| l.face == face))
        .filter_map(|h| brep.edges.get(h.edge)?.curve.as_ref())
        .flat_map(|c| {
            (0..=STATIONS).map(move |k| {
                let f = k as f64 / STATIONS as f64;
                c.geometry
                    .point_at(c.t_start + (c.t_end - c.t_start) * f)
                    .distance_to(p)
            })
        })
        .fold(f64::INFINITY, f64::min)
}

/// Per face, how many triangles read Outside with their centroid farther
/// than `past_edge` chord heights from the face's edges.
fn outside_counts(script: &str, past_edge: f64) -> Vec<(String, usize, usize)> {
    let path = format!("{}/examples/{script}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(&path).expect("script");
    let mut host = popkern_rhai::ScriptHost::with_options(Default::default());
    let run = host.run(&source, script).expect("runs");
    // A model's bodies in body order, an assembly's occurrences in
    // placement order (world frame), and the metres in the script's
    // length unit (the display chord is read in it).
    let (bodies, unit): (Vec<popkern_core::topology::BRep>, f64) = match (run.model, run.assembly) {
        (Some(mut model), _) => (
            model
                .to_parts_all()
                .expect("parts")
                .into_iter()
                .map(|p| p.brep().clone())
                .collect(),
            model.length_unit().to_si(1.0),
        ),
        (None, Some(mut assembly)) => {
            let unit = assembly.length_unit().map_or(1e-3, |u| u.to_si(1.0));
            (
                assembly
                    .flatten()
                    .expect("flatten")
                    .into_iter()
                    .map(|o| o.brep)
                    .collect(),
                unit,
            )
        }
        (None, None) => panic!("{script}: returns a model or an assembly"),
    };
    let mut rows = Vec::new();
    for (pi, brep) in bodies.iter().enumerate() {
        let options = popkern_mesh::TessellationOptions::display().in_length_unit(unit);
        let mesh = popkern_mesh::tessellate(brep, &options).expect("mesh");
        for fm in &mesh.face_meshes {
            let surface = &brep.faces[fm.face]
                .surface
                .as_ref()
                .expect("surface")
                .geometry;
            let mut outside = 0;
            for t in &fm.triangles {
                let [a, b, c] = t.map(|i| fm.vertices[i].position);
                let centroid = popkern_core::geometry::Point3::new(
                    (a.x + b.x + c.x) / 3.0,
                    (a.y + b.y + c.y) / 3.0,
                    (a.z + b.z + c.z) / 3.0,
                );
                if brep
                    .face_point_trim_containment(fm.face, &centroid)
                    .is_some_and(|c| c.containment == FaceUvContainment::Outside)
                    && boundary_distance(brep, fm.face, &centroid)
                        > past_edge * options.chord_height
                {
                    outside += 1;
                }
            }
            if outside > 0 {
                rows.push((
                    format!("{script}#{pi} {:?} {}", fm.face, surface.kind_name()),
                    outside,
                    fm.triangles.len(),
                ));
            }
        }
    }
    rows
}

#[test]
fn rounded_box_faces_contain_their_own_triangles() {
    let rows = outside_counts("hinged_box", 0.0);
    assert!(rows.is_empty(), "triangles classified Outside: {rows:?}");
}

#[test]
fn a_die_pip_cap_contains_its_own_triangles() {
    let rows: Vec<_> = outside_counts("polyhedral_dice", 0.0)
        .into_iter()
        .filter(|(name, _, _)| name.contains("Sphere"))
        .collect();
    assert!(
        rows.is_empty(),
        "sphere triangles classified Outside: {rows:?}"
    );
}

#[test]
fn helical_thread_and_coil_faces_contain_their_own_triangles() {
    for script in [
        "hex_bolt",
        "angled_fitting",
        "countersunk_joint",
        "coil_spring",
    ] {
        // A triangle on a chord of a curved edge can lie past the curve by
        // the chord's own height (the sharp corner of the fitting's runout
        // face, 0.004 mm past). A centroid on another turn is a pitch off.
        let rows = outside_counts(script, 1.0);
        assert!(
            rows.is_empty(),
            "{script}: triangles classified Outside: {rows:?}"
        );
    }
}
