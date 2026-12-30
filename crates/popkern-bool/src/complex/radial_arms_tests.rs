use super::super::model::FaceOwner;
use super::super::radial::{FaceGeometry, RadialDecline, order_radially};
use super::*;
use popkern_core::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::BRep;
use popkern_core::topology::radial_order::same_cycle;

/// Two planes crossing along x, the line cut at `x = 1`: a long piece and one
/// of `rest`, run toward the cut (`back`) or away from it. A third edge leaves
/// the cut, a seam of the first plane's face or an edge bounding it.
fn cut_crossing(rest: f64, back: bool, seam: bool) -> (BRep, CellComplex) {
    let mut brep = BRep::unit_cube().expect("cube");
    let faces: Vec<FaceHandle> = brep.faces.keys().take(2).collect();
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let origin = Point3::new(0.0, 0.0, 0.0);
    for (&face, (normal, across)) in faces.iter().zip([(z, y), (y, z)]) {
        brep.faces[face].surface = Some(SurfaceOnFace {
            geometry: SurfaceGeometry::Plane {
                origin,
                normal,
                u_axis: x,
                v_axis: across,
            },
            orientation: true,
        });
    }
    let mut c = CellComplex::new(1);
    let mut vertex = |x: f64, y: f64| c.add_vertex(Point3::new(x, y, 0.0), 1e-8, None);
    let (a, cut, b, off) = (
        vertex(0.0, 0.0),
        vertex(1.0, 0.0),
        vertex(1.0 + rest, 0.0),
        vertex(1.0, 1.0),
    );
    let long = c.add_edge(a, cut, None, 1e-8, None);
    let short = if back {
        c.add_edge(b, cut, None, 1e-8, None)
    } else {
        c.add_edge(cut, b, None, 1e-8, None)
    };
    let across = c.add_edge(cut, off, None, 1e-8, None);
    let mut sheet = |edge: EdgeId, face: FaceHandle, forward: bool| {
        let owner = FaceOwner {
            operand: 0,
            face,
            same_sense: true,
        };
        let id = c.add_face(vec![owner], true, Vec::new());
        c.add_loop(id, &[(edge, forward, None)], true)
            .expect("loop");
    };
    for (edge, along) in [(long, true), (short, !back)] {
        for face in &faces {
            // Each plane goes on both ways from the line.
            sheet(edge, *face, along);
            sheet(edge, *face, !along);
        }
    }
    sheet(across, faces[0], true);
    if seam {
        sheet(across, faces[0], false);
    }
    (brep, c)
}

fn ordered(rest: f64, back: bool, seam: bool) -> Result<Vec<usize>, RadialDecline> {
    let (brep, mut c) = cut_crossing(rest, back, seam);
    let geo = FaceGeometry {
        operands: &[&brep],
        graph: None,
    };
    order_radially(&mut c, &geo, 1e-4, 1e-8)?;
    Ok(c.edges[1].radial.iter().map(|f| f.index()).collect())
}

/// A stub past a seam takes the order of the line it goes on from, the one
/// read about it where it is long enough to read, whichever way it runs. One
/// of no length at all is ordered so; past an edge bounding the face it is
/// read on its own, and can't be.
#[test]
fn a_stub_past_a_seam_is_ordered_as_the_line_it_goes_on_from() {
    for back in [false, true] {
        let read = ordered(0.5, back, false).expect("read on its own");
        let carried = ordered(0.5, back, true).expect("carried over the seam");
        assert!(same_cycle(&read, &carried), "{back}: {read:?} {carried:?}");
        let stub = ordered(0.0, back, true).expect("a stub is carried");
        assert!(same_cycle(&read, &stub), "{back}: {read:?} {stub:?}");
        assert!(ordered(0.0, back, false).is_err());
    }
}
