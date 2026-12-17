//! Oblique plane-cone section: exact rational conic construction.
//!
//! Split from `plane_cone.rs` (structural 500-line cap). See
//! [`case_oblique`] for the shoulder-point construction notes.

use super::*;
use popkern_math::PortableMath;

// ── Oblique (ellipse) ───────────────────────────────────────────────────

/// Compute the 3D point on the cone-plane intersection at cone angle `u`.
///
/// The cone parameterization is:
///   P(u,v) = apex + axis*v + perp1*(v*tan_ha*cos(u)) + perp2*(v*tan_ha*sin(u))
///
/// The plane constraint is: (P - po) · pn = 0
///
/// Solving for v:  v(u) = c / (a + b*cos(u) + d*sin(u))
/// where:
///   c = (po - apex) · pn
///   a = ca · pn
///   b = perp1 · pn * tan_ha
///   d = perp2 · pn * tan_ha
#[allow(clippy::too_many_arguments)]
fn oblique_point(
    apex: Point3,
    perp1: Vec3,
    perp2: Vec3,
    ca: Vec3,
    tan_ha: f64,
    c: f64,
    a: f64,
    b: f64,
    d: f64,
    u: f64,
) -> Point3 {
    let denom = a + b * u.pcos() + d * u.psin();
    let v = c / denom;
    let r = v * tan_ha;
    apex + ca * v + perp1 * (r * u.pcos()) + perp2 * (r * u.psin())
}

/// General oblique case: intersection is an ellipse on the cone.
///
/// The curve keeps the cardinal cone-angle phase (quarters at u = 0,
/// π/2, π, 3π/2, winding about the cone axis — the same start/seam and
/// orientation as the perpendicular circle), and each quarter is an
/// EXACT rational conic arc: the middle control point is the
/// intersection of the endpoint tangent lines, and the weight comes
/// from the shoulder point where the true section crosses the median
/// from the chord midpoint to that intersection (w = s/(1−s); for a
/// circle quarter this reproduces 1/√2). The earlier `P + 1·T`
/// construction was not a valid rational conic and deviated from the
/// cone by more than a millimetre on shallow countersink
/// configurations — the PK-154 intersecting-wires defect.
///
/// Returns `None` for hyperbola/parabola (the denominator can reach
/// zero) and for degenerate arc geometry, signaling fallback to
/// marching.
#[allow(clippy::too_many_arguments)]
pub(super) fn case_oblique(
    po: Point3,
    pn: Vec3,
    pu: Vec3,
    pv: Vec3,
    apex: Point3,
    ca: Vec3,
    half_angle: f64,
    cvr: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let (perp1, perp2) = orthonormal_basis(ca);
    let tan_ha = half_angle.ptan();

    let c = (po - apex).dot(&pn);
    let a = ca.dot(&pn);
    let b = perp1.dot(&pn) * tan_ha;
    let d = perp2.dot(&pn) * tan_ha;

    // Ellipse condition: a² > b² + d² (denominator never zero).
    let disc = a * a - b * b - d * d;
    if disc < tol.angular() * tol.angular() {
        // Parabola or hyperbola: fall through to marching.
        return None;
    }

    // Check that v is positive for all u (intersection on the real cone half).
    // v(u) = c / (a + b*cos(u) + d*sin(u)).
    // The denominator ranges in [a - sqrt(b²+d²), a + sqrt(b²+d²)].
    let amp = (b * b + d * d).sqrt();
    let v_at_min = c / (a - amp);
    let v_at_max = c / (a + amp);
    if v_at_min < tol.linear() || v_at_max < tol.linear() {
        // The intersection is on the "wrong" side of the apex or
        // partially behind it.  Return empty.
        return Some(vec![]);
    }

    let pt = |u: f64| oblique_point(apex, perp1, perp2, ca, tan_ha, c, a, b, d, u);

    // Tangent at cone angle u (lies in the cutting plane):
    // dP/du = dv/du * (axis + perp1*tan_ha*cos(u) + perp2*tan_ha*sin(u))
    //       + v * (perp1*(-tan_ha*sin(u)) + perp2*(tan_ha*cos(u)))
    let tang = |u: f64| -> Vec3 {
        let denom = a + b * u.pcos() + d * u.psin();
        let v = c / denom;
        let dv_du = c * (b * u.psin() - d * u.pcos()) / (denom * denom);
        let from_v_change =
            (ca + perp1 * (tan_ha * u.pcos()) + perp2 * (tan_ha * u.psin())) * dv_du;
        let from_u_change = (perp1 * (-tan_ha * u.psin()) + perp2 * (tan_ha * u.pcos())) * v;
        from_v_change + from_u_change
    };

    // In-plane 2D frame for the tangent-line intersection.
    let e1 = pn.cross(&ca).normalized().unwrap_or_else(|| {
        // pn ∥ ca is the perpendicular case, unreachable here, but stay
        // total: any in-plane direction works.
        orthonormal_basis(pn).0
    });
    let e2 = pn.cross(&e1);
    let to_2d = |x: Point3| -> (f64, f64) {
        let r = x - po;
        (r.dot(&e1), r.dot(&e2))
    };

    let cos2 = half_angle.pcos() * half_angle.pcos();
    // One root of the double-cone quadratic along X(s) = m + s·dir,
    // s ∈ (0, 1): f > 0 inside the section, f < 0 outside, so the
    // bracketed sign change has exactly one root.
    let shoulder_fraction = |m: Point3, dir: Vec3| -> Option<f64> {
        let wm = m - apex;
        let alpha = wm.dot(&ca);
        let beta = dir.dot(&ca);
        let qa = beta * beta - cos2 * dir.dot(&dir);
        let qb = 2.0 * (alpha * beta - cos2 * wm.dot(&dir));
        let qc = alpha * alpha - cos2 * wm.dot(&wm);
        let discriminant = qb * qb - 4.0 * qa * qc;
        if discriminant < 0.0 {
            return None;
        }
        let sqrt_disc = discriminant.sqrt();
        let candidates = if qa.abs() < 1.0e-300 {
            [(-qc / qb), f64::NAN]
        } else {
            [
                (-qb + sqrt_disc) / (2.0 * qa),
                (-qb - sqrt_disc) / (2.0 * qa),
            ]
        };
        candidates
            .into_iter()
            .find(|s| s.is_finite() && *s > 0.0 && *s < 1.0)
    };

    // Each arc between cone angles u0 and u2 is the rational quadratic
    // inside its tangent triangle, the short way round the section from
    // p0 to p2: valid only while the section's tangent turns under a half
    // turn over it. A near-parabolic ellipse turns most of a turn round
    // its far end within one quarter of cone angle, and its quarter there
    // came out as the complementary arc, retracing the next one (a box
    // face's edge crossed the record twice at one point and the face
    // dropped it: the generated corpus's box x cone crossings). The
    // quarters are halved until every arc turns under a quarter turn;
    // the cardinal phase (knot k/4 at cone angle k·π/2) is kept.
    let in_plane = |t: Vec3| (t.dot(&e1), t.dot(&e2));
    // Accumulated over substeps: the angle between the end tangents
    // alone wraps (three quarters of a turn reads as one).
    let turn = |u0: f64, u2: f64| {
        const SUBSTEPS: u32 = 16;
        (0..SUBSTEPS)
            .map(|i| {
                let at = |j: u32| u0 + (u2 - u0) * f64::from(j) / f64::from(SUBSTEPS);
                let (a0, b0) = in_plane(tang(at(i)));
                let (a2, b2) = in_plane(tang(at(i + 1)));
                (a0 * b2 - b0 * a2).patan2(a0 * a2 + b0 * b2).abs()
            })
            .sum::<f64>()
    };
    let mut per_quarter = 1u32;
    while per_quarter < 64 {
        let n = 4 * per_quarter;
        let step = std::f64::consts::TAU / f64::from(n);
        let worst = (0..n)
            .map(|k| turn(f64::from(k) * step, f64::from(k + 1) * step))
            .fold(0.0_f64, f64::max);
        if worst < std::f64::consts::FRAC_PI_2 {
            break;
        }
        per_quarter *= 2;
    }
    let arcs = 4 * per_quarter;
    let step = std::f64::consts::TAU / f64::from(arcs);
    let mut control_points: Vec<Point3> = Vec::with_capacity(2 * arcs as usize + 1);
    let mut weights: Vec<f64> = Vec::with_capacity(2 * arcs as usize + 1);
    control_points.push(pt(0.0));
    weights.push(1.0);
    for k in 0..arcs {
        let u0 = f64::from(k) * step;
        let u2 = u0 + step;
        let p0 = pt(u0);
        let p2 = if k + 1 == arcs {
            control_points[0]
        } else {
            pt(u2)
        };
        let t0 = tang(u0);
        let t2 = tang(u2);
        // Tangent-line intersection in the cutting plane.
        let (x0, y0) = to_2d(p0);
        let (x2, y2) = to_2d(p2);
        let (dx0, dy0) = (t0.dot(&e1), t0.dot(&e2));
        let (dx2, dy2) = (t2.dot(&e1), t2.dot(&e2));
        let det = dx0 * (-dy2) - (-dx2) * dy0;
        if det.abs() < (1.0e-14 * crate::tuned_scale().powi(2)) {
            // Degenerate arc (near-parabolic): let marching serve it.
            return None;
        }
        let rhs = (x2 - x0, y2 - y0);
        let s0 = (rhs.0 * (-dy2) - (-dx2) * rhs.1) / det;
        let p1 = p0 + t0 * s0;
        let m = Point3::new(
            0.5 * (p0.x + p2.x),
            0.5 * (p0.y + p2.y),
            0.5 * (p0.z + p2.z),
        );
        let s = shoulder_fraction(m, p1 - m)?;
        let w = s / (1.0 - s);
        control_points.push(p1);
        weights.push(w);
        control_points.push(p2);
        weights.push(1.0);
    }
    let mut knots = vec![0.0; 3];
    for k in 1..arcs {
        let at = f64::from(k) / f64::from(arcs);
        knots.extend([at, at]);
    }
    knots.extend([1.0; 3]);
    let curve_3d = NurbsCurve {
        degree: 2,
        knots,
        control_points,
        weights,
    };

    // UV on plane: project all control points (affine map — the
    // rational conic maps exactly).
    let uv_plane = {
        let cps: Vec<Point3> = curve_3d
            .control_points
            .iter()
            .map(|p| plane_uv_pt(*p, po, pu, pv))
            .collect();
        NurbsCurve {
            degree: 2,
            knots: curve_3d.knots.clone(),
            control_points: cps,
            weights: curve_3d.weights.clone(),
        }
    };

    let uv_cone = cone_uv_curve(&curve_3d, apex, ca, half_angle, cvr, tol)?;

    let (uv1, uv2) = if swapped {
        (uv_cone, uv_plane)
    } else {
        (uv_plane, uv_cone)
    };

    Some(vec![SurfaceSurfaceIntersection::Curve(CurveOnSurface {
        curve_3d,
        curve_uv1: uv1,
        curve_uv2: uv2,
        is_closed: true,
    })])
}

#[cfg(test)]
#[path = "plane_cone_oblique_tests.rs"]
mod tests;
