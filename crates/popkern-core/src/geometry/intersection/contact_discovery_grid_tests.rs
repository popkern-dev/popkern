//! Every touch has a seed, however near another extremum of the gap.

use super::super::{ParamWindow, find_surface_contacts};
use crate::geometry::intersection::contact_classify::{ContactScale, SurfaceContactKind};
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use std::f64::consts::TAU;

/// A repeatable sequence in `[0, 1)`.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Rings touching rods from outside and inside at drawn places, at drawn
/// turns: each touch is found and typed. Recorded failing state: with
/// seeds only where the gap's gradient was locally least, 4 of 400
/// were missed, another extremum of the gap standing within a cell or two
/// (a ring in a box's edge round was served as clear of it).
#[test]
fn every_ring_touching_a_rod_is_found() {
    let mut draw = Draw(20_261_224);
    let mut missed = Vec::new();
    for k in 0..400 {
        let (major, minor) = (0.3 + 0.7 * draw.next(), 0.08 + 0.15 * draw.next());
        let ring = SurfaceGeometry::Torus {
            center: Point3::new(1.0, -2.0, 0.5),
            axis: Vec3::new(0.2, 0.3, 1.0).normalized().unwrap(),
            major_radius: major,
            minor_radius: minor,
        };
        let uv = (TAU * draw.next(), TAU * draw.next());
        let p = ring.point_at(uv.0, uv.1);
        let out = ring.normal_at(uv.0, uv.1).normalized().unwrap();
        let turn = TAU * draw.next();
        let side = out.cross(&Vec3::new(0.3, 1.0, 0.2)).normalized().unwrap();
        let axis = side * turn.cos() + out.cross(&side) * turn.sin();
        let rod = 0.15 + 0.85 * draw.next();
        // Every other rod holds the ring inside it.
        let radius = if k % 2 == 0 { rod } else { 2.0 * rod };
        let to_axis = if k % 2 == 0 { radius } else { -radius };
        let cylinder = SurfaceGeometry::Cylinder {
            origin: p + out * to_axis - axis * 1.5,
            axis,
            radius,
        };
        let scale = ContactScale {
            linear: 1e-8,
            extent: 3.0,
        };
        let (wr, wc): (ParamWindow, ParamWindow) =
            (((0.0, TAU), (0.0, TAU)), ((0.0, TAU), (0.0, 3.0)));
        let found = find_surface_contacts(&ring, wr, &cylinder, wc, scale);
        let held = found
            .contacts
            .iter()
            .find(|c| c.point.distance_to(&p) <= 1e-7);
        let typed = held.is_some_and(|c| {
            matches!(
                c.classification.kind,
                SurfaceContactKind::TangentPoint { .. } | SurfaceContactKind::CrossingPoint { .. }
            )
        });
        if !typed {
            missed.push((k, held.map(|c| c.classification.kind.clone())));
        }
    }
    assert!(missed.is_empty(), "{} missed: {missed:?}", missed.len());
}
