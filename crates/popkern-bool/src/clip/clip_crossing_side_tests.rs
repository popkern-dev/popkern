use super::super::clip_crossing_reports::collapse_crossing_reports;
use super::super::clip_uv::UvCrossing;
use popkern_core::geometry::Point3;
use popkern_core::geometry::PortableMath;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::{BRep, FaceHandle};

/// The top cap of a unit cylinder two high and its plane chart's uv of
/// the axis point.
fn top_cap(brep: &BRep) -> (FaceHandle, (f64, f64)) {
    for (fh, f) in &brep.faces {
        if let Some(SurfaceGeometry::Plane {
            origin,
            u_axis,
            v_axis,
            ..
        }) = f.surface.as_ref().map(|s| &s.geometry)
            && origin.z > 1.0
        {
            let d = Point3::new(0.0, 0.0, 2.0) - *origin;
            return (fh, (d.dot(u_axis), d.dot(v_axis)));
        }
    }
    panic!("no top cap");
}

/// A record in the cap's chart running beside its rim (radius 1) and
/// crossing it at t = 0.3, 0.5 and 0.6: inside, out 1.6e-4, back in a
/// lens 5e-5 deep, out (the cone crossing a cap's rim three times beside
/// a tangent crossing, scene 80).
fn record(centre: (f64, f64)) -> NurbsCurve {
    let n = 400;
    let pts: Vec<Point3> = (0..=n)
        .map(|k| {
            let t = k as f64 / n as f64;
            let r = 1.0 + 0.08 * (t - 0.3) * (t - 0.5) * (t - 0.6);
            let th = 0.5 * t;
            Point3::new(centre.0 + r * th.pcos(), centre.1 + r * th.psin(), 0.0)
        })
        .collect();
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(|k| k as f64 / n as f64));
    knots.push(1.0);
    NurbsCurve {
        degree: 1,
        knots,
        control_points: pts,
        weights: vec![1.0; n + 1],
    }
}

/// A shallow crossing's reports spread along the record: groups of one
/// crossing wider than the duplicate gate and split by it, and a lens
/// shallower than the face polygon's sagitta band, collapse to one
/// crossing each (the record's side of the rim's own pcurve decides).
/// Before the side reading (the polygon alone) the groups at 0.5 and 0.6
/// kept their reports and the excursion outside the rim stayed in
/// (recorded failing state: 20 reports kept).
#[test]
fn spread_reports_of_shallow_crossings_collapse_to_one_each() {
    let tol = Tolerance::default();
    let brep = BRep::cylinder(1.0, 2.0, tol).expect("cylinder");
    let (cap, centre) = top_cap(&brep);
    let boundary = crate::clip::face_uv_boundary(&brep, cap).expect("cap boundary");
    let rim = boundary[0].0;
    let curve = record(centre);
    let report = |t: f64| UvCrossing {
        t_curve: t,
        boundary_he: rim,
        t_boundary: 0.0,
    };
    let mut crossings: Vec<UvCrossing> = Vec::new();
    crossings.extend([0.3, 0.300_004, 0.300_008].map(report));
    crossings.extend([0.5, 0.500_003, 0.500_006, 0.500_009].map(report));
    crossings.extend((0..12).map(|k| report(0.6 + k as f64 * 7.5e-7)));
    crossings.extend([0.600_010_5, 0.600_012].map(report));
    let out = collapse_crossing_reports(&brep, cap, &curve, crossings, &tol);
    let ts: Vec<f64> = out.iter().map(|c| c.t_curve).collect();
    assert_eq!(ts.len(), 3, "one crossing per group: {ts:?}");
    for (t, want) in ts.iter().zip([0.3, 0.5, 0.6]) {
        assert!((t - want).abs() < 2e-5, "crossing {t} near {want}");
    }
}
