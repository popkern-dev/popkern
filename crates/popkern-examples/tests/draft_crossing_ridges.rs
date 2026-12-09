//! Drafted faces whose meeting curves cross: the tangency foundations'
//! draft consumer (design §8.4, F1; foundations plan W6.3).
//!
//! A cross rib: two arms 10 long and 1 thick crossing at their middles,
//! 10 high, the eight long sides drafted about the base and the four
//! ends left upright. Short of meeting, the arms taper and the drafted
//! sides meet one another in the four reflex corners along inclined
//! lines, the cross section at height z a plus of width
//! w = 1 − 2 z tan a (area 20 w − w²). Drafted until the sides meet
//! below the top, each arm is a ridge at height h = 1 / (2 tan a) and
//! the two ridges cross at the centre: the curves the drafted faces meet
//! in cross there, four sides meeting at one point. The top is consumed
//! (`FaceConsumedToRidge`); the volume is 10 h − h / 3 (two prisms less
//! the square pyramid they share).

use popkern_core::geometry::surface::SurfaceEval as _;
use popkern_core::geometry::{Point3, PortableMath, Transform3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_draft::{
    AngleVariation, DraftOptions, DraftSpec, DraftWarning, NeutralReference, draft_faces,
};

fn cross_rib(place: &Transform3, tol: Tolerance) -> BRep {
    let outline = |z: f64| {
        [
            (-5.0, -0.5),
            (-0.5, -0.5),
            (-0.5, -5.0),
            (0.5, -5.0),
            (0.5, -0.5),
            (5.0, -0.5),
            (5.0, 0.5),
            (0.5, 0.5),
            (0.5, 5.0),
            (-0.5, 5.0),
            (-0.5, 0.5),
            (-5.0, 0.5),
        ]
        .iter()
        .map(|&(x, y)| Point3::new(x, y, z))
        .collect::<Vec<_>>()
    };
    BRep::polygon_frustum(&outline(0.0), &outline(10.0), tol)
        .and_then(|b| b.transform(place))
        .expect("cross rib")
}

#[test]
fn a_cross_rib_drafted_until_its_ridges_cross_serves() {
    let tol = Tolerance::default();
    let turned =
        Transform3::rotation_around_axis(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.7, 0.3), 0.6)
            .expect("axis");
    // The sides meet at the top at tan a = 0.5 / 10.
    let meeting = 0.05f64.patan();
    let mut problems = Vec::new();
    for (name, place) in [("identity", Transform3::identity()), ("turned", turned)] {
        let body = cross_rib(&place, tol);
        let on_face = |p: Point3| {
            let p = place.apply_point(&p);
            // On the face's plane and inside its outline's box: each
            // long side's plane holds two faces, one per arm end.
            body.faces
                .iter()
                .find(|(h, f)| {
                    let on_plane = f.surface.as_ref().is_some_and(|s| {
                        s.geometry
                            .closest_point(&p)
                            .is_some_and(|(u, v)| s.geometry.point_at(u, v).distance_to(&p) < 1e-9)
                    });
                    let outline = body.face_outer_loop_positions(*h);
                    let inside = |c: fn(&Point3) -> f64| {
                        let lo = outline.iter().map(c).fold(f64::INFINITY, f64::min);
                        let hi = outline.iter().map(c).fold(f64::NEG_INFINITY, f64::max);
                        (lo - 1e-9..=hi + 1e-9).contains(&c(&p))
                    };
                    on_plane && inside(|q| q.x) && inside(|q| q.y) && inside(|q| q.z)
                })
                .map(|(h, _)| h)
                .expect("side face")
        };
        let sides: Vec<_> = [
            (-3.0, -0.5),
            (3.0, -0.5),
            (-3.0, 0.5),
            (3.0, 0.5),
            (-0.5, -3.0),
            (-0.5, 3.0),
            (0.5, -3.0),
            (0.5, 3.0),
        ]
        .iter()
        .map(|&(x, y)| on_face(Point3::new(x, y, 5.0)))
        .collect();
        let distinct: std::collections::BTreeSet<_> = sides.iter().collect();
        assert_eq!(distinct.len(), 8, "{name}: eight distinct side faces");
        for a in [2f64.to_radians(), 5f64.to_radians(), meeting] {
            let t = a.ptan();
            let specs: Vec<DraftSpec> = sides
                .iter()
                .map(|&face| DraftSpec {
                    face,
                    angle: a,
                    pull_direction: place.apply_direction(&Vec3::new(0.0, 0.0, 1.0)),
                    neutral: NeutralReference::Plane {
                        origin: place.apply_point(&Point3::new(0.0, 0.0, 0.0)),
                        normal: place.apply_direction(&Vec3::new(0.0, 0.0, 1.0)),
                    },
                    angle_variation: AngleVariation::Constant,
                })
                .collect();
            let h = 0.5 / t;
            let meets = h <= 10.0 + 1e-12;
            // Base, 8 sides, 4 ends, and the top unless consumed.
            let (want_volume, want_faces) = if meets {
                (10.0 * h - h / 3.0, 13)
            } else {
                (
                    20.0 * (10.0 - 100.0 * t) - (10.0 - 200.0 * t + 4000.0 * t * t / 3.0),
                    14,
                )
            };
            match draft_faces(&body, &specs, &DraftOptions::default(), tol, None) {
                Ok(r) => {
                    let v = popkern_measure::body_volume(&r.brep, &tol).expect("volume");
                    let ridge = r
                        .warnings
                        .iter()
                        .any(|w| matches!(w, DraftWarning::FaceConsumedToRidge { .. }));
                    if let Some(first) = r.brep.validate_all().first() {
                        problems.push(format!("{name} a={a}: {first}"));
                    } else if (v - want_volume).abs() > 1e-9 * want_volume {
                        problems.push(format!("{name} a={a}: volume {v} for {want_volume}"));
                    } else if r.brep.faces.len() != want_faces || ridge != meets {
                        problems.push(format!(
                            "{name} a={a}: {} faces, ridge {ridge}",
                            r.brep.faces.len()
                        ));
                    }
                }
                Err(e) => problems.push(format!("{name} a={a}: declined {e}")),
            }
        }
    }
    assert!(problems.is_empty(), "{problems:#?}");
}
