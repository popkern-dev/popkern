//! Closed-record parameterization rotation for the cellular boolean.
//!
//! A closed intersection curve must CLOSE at an edge-face hit point
//! when one lies on it: the loop walk enters/bounces off an
//! intersection circle only at its closure node, so a record whose
//! closure sits elsewhere (an offset walk start, a swept boss with a
//! remote seam) is rotated to that convention before graph insertion.
//! Split from `cellular/boolean.rs` under the structural line budget.

/// `record`, closed, reparameterized to close at its parameter `t`
/// (interior), the new closure welded onto `at`. `None` when a split
/// fails.
pub(crate) fn rotate_closed_record_at(
    record: &crate::intersect::IntersectionRecord,
    t: f64,
    at: popkern_core::geometry::Point3,
) -> Option<crate::intersect::IntersectionRecord> {
    let rotate =
        |curve: &popkern_core::geometry::NurbsCurve| -> Option<popkern_core::geometry::NurbsCurve> {
            let (a, b) = curve.split_at(t).ok()?;
            // New curve = b then a, reparameterized to [0, 1] with
            // the join at the original closure (multiplicity-degree
            // interior knot — legal C0 join).
            let (b0, b1) = (b.knots[0], *b.knots.last()?);
            let (a0, a1) = (a.knots[0], *a.knots.last()?);
            let len_b = b1 - b0;
            let len_a = a1 - a0;
            let total = len_a + len_b;
            if total < 1e-12 {
                return None;
            }
            let mut knots: Vec<f64> = b.knots.iter().map(|&k| (k - b0) / total).collect();
            let join = len_b / total;
            // Skip a's leading clamp knots (degree+1 of them) — the
            // join point carries multiplicity = degree from b's tail
            // clamp minus the shared control point.
            let a_knots_tail: Vec<f64> = a
                .knots
                .iter()
                .skip(a.degree + 1)
                .map(|&k| join + (k - a0) / total)
                .collect();
            // Replace b's trailing clamp (degree+1 copies) with
            // multiplicity-degree at the join.
            knots.pop();
            knots.extend(a_knots_tail);
            let mut control_points = b.control_points.clone();
            // JUNCTION CONTINUITY: the splice joins the original END
            // (b's tail) to the original START (a's head). In 3D
            // those coincide, but a UV curve on a periodic chart
            // unwraps continuously, so its two ends differ by one
            // period — splicing raw control points leaves a full-
            // period jump mid-curve and every downstream chart
            // embedding of the rotated record is garbage (measured:
            // the cross-drill pierce loop's drill-chart pcurve).
            // Translate the appended piece so the junction matches;
            // for 3D curves the delta is ~zero and this is a no-op.
            let delta = match (b.control_points.last(), a.control_points.first()) {
                (Some(bl), Some(af)) => *bl - *af,
                _ => popkern_core::geometry::Vec3::zero(),
            };
            control_points.extend(a.control_points.iter().skip(1).map(|&p| p + delta));
            let mut weights = b.weights.clone();
            weights.extend(a.weights.iter().skip(1).copied());
            Some(popkern_core::geometry::NurbsCurve {
                degree: b.degree,
                knots,
                control_points,
                weights,
            })
        };
    let mut out = record.clone();
    out.curve.curve_3d = rotate(&record.curve.curve_3d)?;
    out.curve.curve_uv1 = rotate(&record.curve.curve_uv1)?;
    out.curve.curve_uv2 = rotate(&record.curve.curve_uv2)?;
    // Weld the new closure exactly onto the vertex.
    if let Some(cp) = out.curve.curve_3d.control_points.first_mut() {
        *cp = at;
    }
    if let Some(cp) = out.curve.curve_3d.control_points.last_mut() {
        *cp = at;
    }
    Some(out)
}
