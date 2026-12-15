//! Size tables for the heads that carry a drive (PK-1416), millimetres.
//! Read from suppliers' reproductions of the standards (Westfield
//! Fasteners for ISO 14583 and ISO 7380-1, an RS datasheet for
//! ISO 10642's socket sizes), nominal (maximum) values.

/// ISO 14583 hexalobular socket pan head: `(d, dk, k, rf, T, t max)`:
/// head diameter, head height, top radius, the hexalobular socket and
/// its depth.
pub(crate) const PAN_HEAD: &[(f64, f64, f64, f64, u32, f64)] = &[
    (2.0, 4.0, 1.60, 3.2, 6, 0.77),
    (2.5, 5.0, 2.10, 4.0, 8, 1.04),
    (3.0, 5.6, 2.40, 5.0, 10, 1.27),
    (3.5, 7.0, 2.60, 6.0, 15, 1.33),
    (4.0, 8.0, 3.10, 6.5, 20, 1.66),
    (5.0, 9.5, 3.70, 8.0, 25, 1.91),
    (6.0, 12.0, 4.60, 10.0, 30, 2.42),
    (8.0, 16.0, 6.00, 13.0, 45, 3.18),
    (10.0, 20.0, 7.50, 16.0, 50, 4.02),
];

/// ISO 7380-1 hexagon socket button head: `(d, dk, k, s)`: head
/// diameter, head height and the socket across flats.
pub(crate) const BUTTON_HEAD: &[(f64, f64, f64, f64)] = &[
    (3.0, 5.7, 1.65, 2.0),
    (4.0, 7.6, 2.20, 2.5),
    (5.0, 9.5, 2.75, 3.0),
    (6.0, 10.5, 3.30, 4.0),
    (8.0, 14.0, 4.40, 5.0),
    (10.0, 17.5, 5.50, 6.0),
    (12.0, 21.0, 6.60, 8.0),
];

/// ISO 10642 countersunk head hexagon socket across flats: `(d, s)`.
pub(crate) const COUNTERSUNK_SOCKET: &[(f64, f64)] = &[
    (3.0, 2.0),
    (4.0, 2.5),
    (5.0, 3.0),
    (6.0, 4.0),
    (8.0, 5.0),
    (10.0, 6.0),
    (12.0, 8.0),
    (16.0, 10.0),
];

/// The row of `table` for major diameter `d` (millimetres).
pub(crate) fn row<T: Copy>(table: &[T], d: f64, key: impl Fn(&T) -> f64) -> Option<T> {
    table.iter().find(|r| (key(r) - d).abs() <= 1e-6).copied()
}
