//! Pointed cross drives, made as their driver points are drawn (ISO
//! 8764-1 Figures 1 and 2): a blank of two cones and the blade's
//! cylinder, less one straight flute between each pair of wings. A
//! flute's section is drawn square to its root, which tilts off the
//! axis, so every wall of a wing is a plane.

use std::f64::consts::PI;

use popkern_core::geometry::transform::Transform3;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::tolerance::Tolerance;
use popkern_core::topology::BRep;
use popkern_math::PortableMath;
use popkern_math::roots::half_chord_or_touch;
use popkern_sketch::ProfileShape;
use popkern_sketch::profile::PathSegment;

use super::sizes::{CrossPoint, PHILLIPS, POZIDRIV};
use super::spec::{DriveSpec, DriveStyle};
use crate::FastenerError;
use crate::engine::{extrude_shape, intersect, revolved_tool, subtract};

/// Half angle of the cone the wings end on (26°30′).
const WING_CONE_DEG: f64 = 26.5;
/// Slope of the tip cone off the plane square to the axis.
const TIP_CONE_DEG: f64 = 19.0;
/// How much wider than the wings' spacing a flute's flanks open, per
/// side: 46° for four wings (the standard's 92°).
const FLANK_OPENING_DEG: f64 = 1.0;
/// Mouth of a recess cut to its default depth, over the blade diameter:
/// about the recess widths of ISO 7045 pan heads (PH2 in M4: 4.4 mm).
const DEFAULT_MOUTH: f64 = 0.75;

const STAGE: &str = "cross drive bit";

fn tan_deg(a: f64) -> f64 {
    a.to_radians().ptan()
}

/// A cross point scaled to the drive's size, with its wing count.
pub(super) struct Cross {
    wings: u32,
    point: CrossPoint,
}

impl Cross {
    /// The point of a cross-style drive: its table row, the nearest row
    /// scaled for a size between rows.
    pub(super) fn of(spec: &DriveSpec) -> Option<Cross> {
        let blade = spec.size / spec.millimetre;
        let (wings, row) = match spec.style {
            DriveStyle::Phillips => (4, nearest(PHILLIPS, blade)),
            DriveStyle::Pozidriv => (4, nearest(POZIDRIV.map(pozidriv_point), blade)),
            // Representative: no standard exists. The flutes are a PH's,
            // opened for three wings.
            DriveStyle::TriPoint => (
                3,
                CrossPoint {
                    blade: 1.0,
                    b: 0.2,
                    e: 0.12,
                    g: 0.385,
                    root_angle: Some(150.0),
                    root_radius: 0.0,
                    root_tilt: 5.75,
                    flank_tilt: 5.75,
                },
            ),
            _ => return None,
        };
        let s = spec.size / row.blade;
        let point = CrossPoint {
            blade: row.blade * s,
            b: row.b * s,
            e: row.e * s,
            g: row.g * s,
            root_radius: row.root_radius * s,
            ..row
        };
        Some(Cross { wings, point })
    }

    /// Height of the tip cone, its edge down to its apex.
    fn tip_height(&self) -> f64 {
        self.point.g / 2.0 * tan_deg(TIP_CONE_DEG)
    }

    /// The depth whose mouth is [`DEFAULT_MOUTH`] blade diameters wide.
    pub(super) fn default_depth(&self) -> f64 {
        let flare = (DEFAULT_MOUTH * self.point.blade - self.point.g) / 2.0;
        self.tip_height() + flare / tan_deg(WING_CONE_DEG)
    }

    /// The bit from `up` above the surface down to its apex at `depth`.
    pub(super) fn build(
        &self,
        depth: f64,
        up: f64,
        clearance: f64,
        tolerance: Tolerance,
    ) -> Result<BRep, FastenerError> {
        let mut bit = revolved_tool(&self.blank(depth, up, clearance)?, STAGE, tolerance)?;
        // The plane through the point's edge, from which the flutes rise.
        let edge_z = depth - self.tip_height() - clearance / cos_deg(TIP_CONE_DEG);
        let root = self.root_flats(clearance)?;
        let reach = self.point.blade;
        let length = depth + up + reach;
        let step = 2.0 * PI / f64::from(self.wings);
        let place = |shape: ProfileShape<f64>, tilt: f64, k: u32| -> Result<BRep, FastenerError> {
            let prism = extrude_shape(shape, -reach, reach + length, STAGE, tolerance)?;
            let toward = step * (f64::from(k) + 0.5);
            let (c, s) = (toward.pcos(), toward.psin());
            let (lean, rise) = (tilt.to_radians().psin(), tilt.to_radians().pcos());
            let from_axis = self.point.b / 2.0;
            let placement = Transform3::from_axis_placement(
                Point3::new(from_axis * c, from_axis * s, edge_z),
                Vec3::new(lean * c, lean * s, -rise),
                Vec3::new(rise * c, rise * s, lean),
            )
            .map_err(|e| construction(format!("flute placement failed: {e}")))?;
            prism
                .transform(&placement)
                .map_err(|e| construction(format!("flute placement failed: {e}")))
        };
        for k in 0..self.wings {
            let flute = match &root {
                Root::OneTilt(shape) => place(shape.clone(), self.point.root_tilt, k)?,
                Root::TwoTilts { flanks, ribs } => {
                    let flanks = place(flanks.clone(), self.point.flank_tilt, k)?;
                    let ribs = place(ribs.clone(), self.point.root_tilt, k)?;
                    intersect(&flanks, &ribs, STAGE, tolerance)?
                }
            };
            bit = subtract(&bit, &flute, STAGE, tolerance)?;
        }
        Ok(bit)
    }

    /// Meridian of the blank as (radius, z), +Z toward the apex.
    fn blank(&self, depth: f64, up: f64, clearance: f64) -> Result<Vec<(f64, f64)>, FastenerError> {
        let (wing, tip) = (tan_deg(WING_CONE_DEG), tan_deg(TIP_CONE_DEG));
        // Radius of the wing cone at height w over the edge's plane.
        let base = self.point.g / 2.0 + clearance / cos_deg(WING_CONE_DEG);
        let apex = -self.tip_height() - clearance / cos_deg(TIP_CONE_DEG);
        let edge = (base * tip + apex) / (1.0 - wing * tip);
        let z = |w: f64| depth + apex - w;
        if z(edge) <= 0.0 {
            return Err(FastenerError::InvalidSpec {
                field: "depth",
                value: depth,
                requirement: "deeper than the drive's pointed tip",
            });
        }
        let blade = self.point.blade / 2.0 + clearance;
        let shoulder = (blade - base) / wing;
        let mut points = vec![(0.0, -up)];
        if z(shoulder) > -up {
            points.push((blade, -up));
            points.push((blade, z(shoulder)));
        } else {
            let top = depth + apex + up;
            points.push((base + top * wing, -up));
        }
        points.push((base + edge * wing, z(edge)));
        points.push((0.0, depth));
        Ok(points)
    }

    /// The flute's section: x away from the axis, measured from the
    /// root, y across. A clearance moves the flute's walls off the wings.
    fn root_flats(&self, clearance: f64) -> Result<Root, FastenerError> {
        let p = &self.point;
        let flank_deg = 180.0 / f64::from(self.wings) + FLANK_OPENING_DEG;
        let (flank, sin_flank) = (tan_deg(flank_deg), flank_deg.to_radians().psin());
        let far = 1.5 * p.blade;
        let Some(root_angle) = p.root_angle else {
            // A round root of radius R about (R, 0), shrunk by the
            // clearance about its centre.
            let big = p.root_radius;
            let r = big - clearance;
            if r <= 0.0 {
                return Err(construction(format!(
                    "a clearance of {clearance} closes the flute's root radius {big}"
                )));
            }
            let touch = [big - r * sin_flank, r * flank_deg.to_radians().pcos()];
            let wide = touch[1] + (far - touch[0]) * flank;
            return Ok(Root::OneTilt(ProfileShape::Path {
                start: [touch[0], -touch[1]],
                segments: vec![
                    PathSegment::Line { to: [far, -wide] },
                    PathSegment::Line { to: [far, wide] },
                    PathSegment::Line { to: touch },
                    PathSegment::Arc {
                        via: [big - r, 0.0],
                        to: [touch[0], -touch[1]],
                    },
                ],
            }));
        };
        let half_root = (root_angle / 2.0).to_radians();
        let flat = half_root.ptan();
        // Where the flats' and the flanks' lines cross the middle.
        let corner = p.e / 2.0 / flat;
        let flats_at = clearance / half_root.psin();
        let flanks_at = corner - p.e / 2.0 / flank + clearance / sin_flank;
        let wide = (far - flanks_at) * flank;
        if p.root_tilt == p.flank_tilt {
            let x = (flats_at * flat - flanks_at * flank) / (flat - flank);
            let y = (x - flats_at) * flat;
            return Ok(Root::OneTilt(ProfileShape::Polygon {
                points: vec![[flats_at, 0.0], [x, -y], [far, -wide], [far, wide], [x, y]],
            }));
        }
        let over = 1.5 * wide;
        let x = flats_at + over / flat;
        Ok(Root::TwoTilts {
            flanks: ProfileShape::Polygon {
                points: vec![[flanks_at, 0.0], [far, -wide], [far, wide]],
            },
            ribs: ProfileShape::Polygon {
                points: vec![
                    [flats_at, 0.0],
                    [x, -over],
                    [2.0 * far, -over],
                    [2.0 * far, over],
                    [x, over],
                ],
            },
        })
    }
}

/// A flute's section, or the two sections whose common part it is when
/// its root and its flanks tilt by different angles.
enum Root {
    OneTilt(ProfileShape<f64>),
    TwoTilts {
        flanks: ProfileShape<f64>,
        ribs: ProfileShape<f64>,
    },
}

/// Cosine of an angle in degrees: it turns a distance square to a cone
/// into one along its axis.
fn cos_deg(a: f64) -> f64 {
    a.to_radians().pcos()
}

fn construction(detail: String) -> FastenerError {
    FastenerError::Construction {
        stage: STAGE.into(),
        detail,
    }
}

fn nearest<const N: usize>(rows: [CrossPoint; N], blade: f64) -> CrossPoint {
    let mut best = rows[0];
    for row in rows {
        if (row.blade - blade).abs() < (best.blade - blade).abs() {
            best = row;
        }
    }
    best
}

/// A PZ row as flats. Between two wings `f` thick a rib reaches `b / 2`
/// along the bisector, blended into each wing by an arc of radius `r`;
/// the flat from the rib's tip to where the arc meets the wing stands in
/// for the arc, on the side that leaves the driver room.
fn pozidriv_point(row: (f64, f64, f64, f64, f64, f64, f64)) -> CrossPoint {
    let (blade, b, f, g, r, root_tilt, flank_tilt) = row;
    let tip = b / 2.0 / 2.0_f64.sqrt();
    let off = f / 2.0 + r - tip;
    let along = tip + half_chord_or_touch(r, off);
    let corner = (along + f / 2.0) / 2.0_f64.sqrt() - b / 2.0;
    let half_width = (along - f / 2.0) / 2.0_f64.sqrt();
    CrossPoint {
        blade,
        b,
        e: 2.0 * half_width,
        g,
        root_angle: Some(2.0 * half_width.patan2(corner).to_degrees()),
        root_radius: 0.0,
        root_tilt,
        flank_tilt,
    }
}
