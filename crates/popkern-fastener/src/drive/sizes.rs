//! Published driver sizes (nominal millimetres). Only sizes with a
//! published table have a designation; the other styles take their
//! dimensions from the caller.

/// (socket number, A across lobes, B across flutes): ISO 10664:2014
/// Table 1.
pub(super) const TORX: &[(u32, f64, f64)] = &[
    (1, 0.9, 0.6),
    (2, 1.0, 0.7),
    (3, 1.2, 0.85),
    (4, 1.35, 1.0),
    (5, 1.5, 1.1),
    (6, 1.75, 1.27),
    (7, 2.1, 1.5),
    (8, 2.4, 1.75),
    (9, 2.6, 1.9),
    (10, 2.8, 2.05),
    (15, 3.35, 2.4),
    (20, 3.95, 2.85),
    (25, 4.5, 3.25),
    (27, 5.1, 3.68),
    (30, 5.6, 4.05),
    (40, 6.75, 4.85),
    (45, 7.93, 5.64),
    (50, 8.95, 6.45),
    (55, 11.35, 8.05),
    (60, 13.45, 9.6),
    (70, 15.7, 11.2),
    (80, 17.75, 12.8),
    (90, 20.2, 14.4),
    (100, 22.4, 16.0),
];

/// (designation, across flats): square drive, ASME B18.6.3 type III
/// recess across flats, maximum.
pub(super) const SQUARE: &[(&str, f64)] = &[
    ("00", 1.3),
    ("0", 1.80),
    ("1", 2.31),
    ("2", 2.86),
    ("3", 3.38),
    ("4", 4.85),
];

/// (designation, across lobes): pentalobe sizes as tool makers list
/// them; no standard exists.
pub(super) const PENTALOBE: &[(&str, f64)] = &[("2", 0.8), ("5", 1.2), ("6", 1.5)];

/// (blade width, blade thickness): flat blades, ISO 2380-1.
pub(super) const SLOTTED: &[(f64, f64)] = &[
    (2.0, 0.4),
    (2.5, 0.4),
    (3.0, 0.5),
    (3.5, 0.6),
    (4.0, 0.8),
    (4.5, 1.0),
    (5.5, 1.0),
    (6.5, 1.2),
    (8.0, 1.2),
    (10.0, 1.6),
    (12.0, 2.0),
    (14.0, 2.5),
];

/// One cross driver point. Lengths in millimetres, angles in degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct CrossPoint {
    /// Blade diameter.
    pub blade: f64,
    /// Diameter across opposite flute roots at the point's edge.
    pub b: f64,
    /// Width of a flute's root, across its corners with the flanks.
    pub e: f64,
    /// Diameter of the point's edge, where its two cones meet.
    pub g: f64,
    /// Angle between a flute's two root flats (`None`: the root is
    /// round, see `root_radius`).
    pub root_angle: Option<f64>,
    /// Root radius of a round-rooted flute.
    pub root_radius: f64,
    /// Tilt of the flute's root off the axis.
    pub root_tilt: f64,
    /// Tilt of the flute's flanks off the axis.
    pub flank_tilt: f64,
}

/// Type PH points: ISO 8764-1:1999 Table 1, the point with the most
/// material, so a recess of the same size takes every point in tolerance.
/// That is the largest b, g and tilt but the smallest e, root angle and
/// root radius: each of those three moves the flanks off the wings.
pub(super) const PHILLIPS: [CrossPoint; 5] = [
    ph(3.0, 0.61, 0.29, 0.84, None, 7.0),
    ph(4.5, 1.03, 0.49, 1.30, Some(138.0), 7.0),
    ph(6.0, 1.56, 1.08, 2.31, Some(140.0), 5.75),
    ph(8.0, 2.52, 2.07, 3.84, Some(146.0), 5.75),
    ph(10.0, 3.60, 2.71, 5.11, Some(153.0), 7.0),
];

const fn ph(blade: f64, b: f64, e: f64, g: f64, root_angle: Option<f64>, tilt: f64) -> CrossPoint {
    CrossPoint {
        blade,
        b,
        e,
        g,
        root_angle,
        root_radius: 0.21,
        root_tilt: tilt,
        flank_tilt: tilt,
    }
}

/// Type PZ points (ISO 8764-1:1999 Table 2, largest point): (blade
/// diameter, b, wing thickness f, g, rib radius r, root tilt β, flank
/// tilt γ).
pub(super) const POZIDRIV: [(f64, f64, f64, f64, f64, f64, f64); 5] = [
    (3.0, 0.78, 0.45, 0.92, 0.10, 8.25, 4.0 + 53.0 / 60.0),
    (4.5, 1.19, 0.71, 1.40, 0.13, 8.25, 4.0 + 53.0 / 60.0),
    (6.0, 1.78, 1.00, 2.44, 0.30, 6.0 + 50.0 / 60.0, 3.5),
    (8.0, 2.65, 1.38, 3.96, 0.36, 6.0 + 50.0 / 60.0, 3.5),
    (10.0, 4.02, 2.10, 5.18, 0.51, 8.25, 4.0 + 53.0 / 60.0),
];
