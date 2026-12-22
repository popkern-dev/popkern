//! STEP round trip of entity tolerances (tolerant-modeling-foundations
//! T5, §1.1 item 5).
//!
//!     cargo run --release -p popkern-assembly --example step_tolerance_roundtrip -- <dir>
//!
//! For every `.stp`/`.step` file in `<dir>` (the CAx-IF corpus): import,
//! export the imported document, import that again, and match each
//! vertex by position and each edge by its ends and its curve's middle
//! across the two imports, body by body. A STEP file holds one
//! uncertainty per context, so a stamp survives only because import
//! measures it from geometry: each matched pair's effective tolerances
//! must lie within 2x of each other, read past the linear reach (two
//! entities both within the reach are both precise). Prints, per file,
//! the entities matched, unmatched and the worst ratio, and exits
//! nonzero when a ratio passes 2.

use popkern_core::tolerance::Tolerance;
use std::path::Path;

use popkern_core::geometry::Point3;
use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::topology::BRep;
use popkern_io::step::export::{StepExportOptions, export_step};
use popkern_io::step::import::{StepImportOptions, import_step};

/// The ratio a round trip may change an entity's tolerance by.
const ROUND_TRIP_RATIO: f64 = 2.0;

fn bodies(doc: &popkern_io::step::document::StepDocument) -> Vec<BRep> {
    doc.products
        .iter()
        .flat_map(|p| p.shapes.iter())
        .flat_map(|s| s.solids.iter().cloned())
        .collect()
}

/// A vertex's position and effective tolerance.
type VertexKey = (Point3, f64);
/// An edge's keys (both ends and its curve's middle) and effective tolerance.
type EdgeKey = ([Point3; 3], f64);

/// Each vertex's and each edge's key.
fn entities(b: &BRep) -> (Vec<VertexKey>, Vec<EdgeKey>) {
    let vertices = b
        .vertices
        .iter()
        .map(|(h, v)| (v.position, b.vertex_tolerance(h)))
        .collect();
    let edges = b
        .edges
        .iter()
        .filter_map(|(h, e)| {
            let c = e.curve.as_ref()?;
            let g = &c.geometry;
            let mid = g.point_at(0.5 * (c.t_start + c.t_end));
            let (a, z) = (g.point_at(c.t_start), g.point_at(c.t_end));
            Some(([a, z, mid], b.edge_tolerance(h)))
        })
        .collect();
    (vertices, edges)
}

#[derive(Default)]
struct Tally {
    matched: usize,
    unmatched: usize,
    worst: f64,
    worst_at: String,
}

impl Tally {
    fn read(&mut self, what: &str, a: f64, b: f64, reach: f64) {
        self.matched += 1;
        let (a, b) = (a.max(reach), b.max(reach));
        let ratio = a.max(b) / a.min(b);
        if ratio > self.worst {
            self.worst = ratio;
            self.worst_at = format!("{what} {a:.3e} -> {b:.3e}");
        }
    }
}

fn compare(first: &BRep, second: &BRep, tally: &mut Tally) {
    let reach = Tolerance::default()
        .linear()
        .max(Tolerance::default().linear());
    let near = |p: &Point3, q: &Point3| p.distance_to(q) <= 10.0 * reach;
    let (v1, e1) = entities(first);
    let (v2, e2) = entities(second);
    for (p, t) in &v1 {
        match v2.iter().find(|(q, _)| near(p, q)) {
            Some((_, u)) => tally.read("vertex", *t, *u, reach),
            None => tally.unmatched += 1,
        }
    }
    for (k, t) in &e1 {
        let hit = e2.iter().find(|(m, _)| {
            near(&k[2], &m[2])
                && ((near(&k[0], &m[0]) && near(&k[1], &m[1]))
                    || (near(&k[0], &m[1]) && near(&k[1], &m[0])))
        });
        match hit {
            Some((_, u)) => tally.read("edge", *t, *u, reach),
            None => tally.unmatched += 1,
        }
    }
}

fn round_trip(path: &Path) -> Result<Tally, String> {
    let data = std::fs::read(path).map_err(|e| e.to_string())?;
    let options = StepImportOptions::default();
    let first = import_step(&data, &options).map_err(|e| format!("import: {e}"))?;
    let written = export_step(&first.document, &StepExportOptions::default())
        .map_err(|e| format!("export: {e}"))?;
    let second = import_step(&written, &options).map_err(|e| format!("re-import: {e}"))?;
    let (a, b) = (bodies(&first.document), bodies(&second.document));
    if a.len() != b.len() {
        return Err(format!(
            "{} bodies, {} after the round trip",
            a.len(),
            b.len()
        ));
    }
    let mut tally = Tally::default();
    for (x, y) in a.iter().zip(&b) {
        compare(x, y, &mut tally);
    }
    Ok(tally)
}

fn main() {
    let Some(dir) = std::env::args().nth(1) else {
        eprintln!("usage: step_tolerance_roundtrip <dir>");
        std::process::exit(2);
    };
    let mut files: Vec<_> = std::fs::read_dir(&dir)
        .map(|d| d.filter_map(|e| e.ok().map(|e| e.path())).collect())
        .unwrap_or_default();
    files.retain(|p| {
        p.extension()
            .is_some_and(|x| x.eq_ignore_ascii_case("stp") || x.eq_ignore_ascii_case("step"))
    });
    files.sort();
    let (mut worst, mut matched, mut unmatched) = (1.0f64, 0, 0);
    for f in &files {
        let name = f
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        match round_trip(f) {
            Ok(t) => {
                println!(
                    "{name}: {} matched, {} unmatched, worst ratio {:.3} ({})",
                    t.matched,
                    t.unmatched,
                    t.worst.max(1.0),
                    t.worst_at
                );
                worst = worst.max(t.worst);
                matched += t.matched;
                unmatched += t.unmatched;
            }
            Err(e) => println!("{name}: not compared: {e}"),
        }
    }
    println!("total: {matched} matched, {unmatched} unmatched, worst ratio {worst:.3}");
    if worst > ROUND_TRIP_RATIO {
        std::process::exit(1);
    }
}
