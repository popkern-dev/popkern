//! Trim-residue post-filters for Stage 1 records (split from
//! `intersect.rs` under the 500-line structural budget): the
//! op-aware kept-flank drop, boundary/redundancy honesty gates, and
//! the closure witness (PK-465/PK-472/PK-473).

use popkern_core::answer::Answer;
use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::topology::FaceHandle;

use super::intersect::IntersectionRecord;
use crate::error::BoolError;

/// Drop trim-residue records whose flanking regions would be KEPT
/// under `op` (PK-465). A residue's two flanks always classify
/// identically (crossing the other operand's surface EXTENSION
/// changes nothing); when that shared verdict keeps them, the
/// residue is an informationless slit inside a kept region and must
/// not partition the face (measured: a kept deck walked around such
/// a slit and its assembled loop closed with a 1.2 gap). The verdict
/// is measured at the residue midpoint against the other operand —
/// a point on the surface extension BEYOND the other face's trim,
/// so the ray verdict is not knife-edge.
///
/// # Errors
///
/// [`BoolError::MembershipUndecided`] where nothing says whether the other
/// operand holds a residue's midpoint.
pub(crate) fn drop_kept_flank_residues(
    records: &mut Vec<IntersectionRecord>,
    op: crate::BoolOperation,
    brep_a: &popkern_core::topology::BRep,
    brep_b: &popkern_core::topology::BRep,
    aabbs_a: &[(FaceHandle, Aabb)],
    aabbs_b: &[(FaceHandle, Aabb)],
    tolerance: &popkern_core::tolerance::Tolerance,
) -> Result<(), BoolError> {
    use crate::error::PointClassification;
    let trace = popkern_core::trace::trace_enabled("boolean");
    // One verdict per residue holds only between the other operand's
    // boundary crossings: cut residues where it changes first (PK-553).
    crate::intersect_residue_split::split_residues_at_verdict_changes(
        records,
        &crate::intersect_residue_split::OtherOperand {
            brep_a,
            brep_b,
            aabbs_a,
            aabbs_b,
        },
        tolerance,
    );
    // Chord samples + bounding boxes of every ORDINARY record, for
    // the cross-record redundancy gate below.
    let ordinary: Vec<(
        popkern_core::geometry::Point3,
        popkern_core::geometry::Point3,
        Vec<popkern_core::geometry::Point3>,
    )> = records
        .iter()
        .filter(|r| r.residue_owner_a.is_none())
        .map(|r| {
            use popkern_core::geometry::curve::CurveEval as _;
            let (t0, t1) = r.curve.curve_3d.parameter_range();
            let pts: Vec<popkern_core::geometry::Point3> = (0..=16)
                .map(|k| r.curve.curve_3d.point_at(t0 + (t1 - t0) * k as f64 / 16.0))
                .collect();
            let mut lo = popkern_core::geometry::Point3::new(f64::MAX, f64::MAX, f64::MAX);
            let mut hi = popkern_core::geometry::Point3::new(f64::MIN, f64::MIN, f64::MIN);
            for p in &pts {
                lo = popkern_core::geometry::Point3::new(
                    lo.x.min(p.x),
                    lo.y.min(p.y),
                    lo.z.min(p.z),
                );
                hi = popkern_core::geometry::Point3::new(
                    hi.x.max(p.x),
                    hi.y.max(p.y),
                    hi.z.max(p.z),
                );
            }
            (lo, hi, pts)
        })
        .collect();
    let mut undecided = None;
    records.retain(|r| {
        let Some(owner_is_a) = r.residue_owner_a else {
            return true;
        };
        use popkern_core::geometry::curve::CurveEval as _;
        let (t0, t1) = r.curve.curve_3d.parameter_range();
        let mid = r.curve.curve_3d.point_at(0.5 * (t0 + t1));
        // EXPLICIT boundary proximity first: a residue riding the
        // other operand's boundary is the flush class the OnBoundary
        // arm below drops — but multi-ray parity ON a boundary point
        // is a coin flip, and a flush residue voting Inside under a
        // union was RETAINED (measured: the flush gusset's residues
        // ride the arm's bottom edges; the retained slits dead-ended
        // and the loop walk broke with a 29.6 gap). Distance to the
        // other operand's faces is the honest instrument.
        let (other_brep, other_aabbs) = if owner_is_a {
            (brep_b, aabbs_b)
        } else {
            (brep_a, aabbs_a)
        };
        let boundary_gate = tolerance.linear() * 100.0;
        // CROSS-RECORD REDUNDANCY: a residue whose span is already
        // covered by an ORDINARY record's curve partitions nothing —
        // the partition exists as a real two-face edge (measured,
        // PK-472: the impeller's flow-cavity star walls each emit
        // the overhang of their neighbour wall's crossing as a
        // residue — 594 emissions, 346 surviving — and the walk
        // wove the duplicates into the outline loops, breaking a
        // half-edge cycle on a baseline-served boolean). The
        // load-bearing classes (rod over-rim, m6 crest circle, tap
        // in-hole flap) have NO ordinary record along them. Covered
        // means the WHOLE residue lies along one record, within the
        // boundary band (ten tolerances) and the polyline's sag: a
        // midpoint within 400 tolerances of any record dropped a real
        // corner piece 1e-4 long beside a record it only adjoins
        // (two millimetre cylinders crossing tangentially, the rims'
        // crossings 70 tolerances apart; corpus scene 1542).
        // The boundary band: a residue lies along a curve where it lies
        // within ten tolerances of it end to end.
        let band = tolerance.linear() * 10.0;
        let samples: Vec<popkern_core::geometry::Point3> = (0..=4)
            .map(|k| r.curve.curve_3d.point_at(t0 + (t1 - t0) * k as f64 / 4.0))
            .collect();
        {
            let covered = ordinary.iter().any(|(lo, hi, pts)| {
                samples.iter().all(|q| {
                    let inside_box = q.x >= lo.x - band
                        && q.x <= hi.x + band
                        && q.y >= lo.y - band
                        && q.y <= hi.y + band
                        && q.z >= lo.z - band
                        && q.z <= hi.z + band;
                    inside_box && near_polyline(q, pts, band)
                })
            });
            if covered {
                if trace {
                    eprintln!(
                        "  [residue-drop] redundant residue at ({:.3},{:.3},{:.3}) removed (covered by an ordinary record)",
                        mid.x, mid.y, mid.z
                    );
                }
                return false;
            }
        }

        // A residue riding its OWNER face's OWN trim boundary
        // duplicates that boundary and partitions nothing — the walk
        // weaves the duplicate pair into the boundary loop (measured,
        // PK-472: the impeller's flow-cavity floor emitted residues
        // ALONG its 406-point star outline; the assembled loops
        // interleaved original and duplicate edges at identical
        // positions and the boolean declined with a broken half-edge
        // cycle). The load-bearing classes cross their owner's
        // INTERIOR — a slit tracing the owner's own boundary never
        // separates regions. Riding means end to end within the band:
        // a midpoint within 100 tolerances dropped a corner piece
        // crossing its owner 30 tolerances off its rim (scene 1542).
        {
            let (own_brep, own_face) = if owner_is_a {
                (brep_a, r.face_a)
            } else {
                (brep_b, r.face_b)
            };
            // An edge whose box is past the gate cannot bring the
            // distance under it (PK-815: a disc face's 61 edges per
            // residue).
            let min_d = samples
                .iter()
                .map(|q| owner_boundary_distance(own_brep, own_face, q, band))
                .fold(0.0_f64, f64::max);
            if min_d < band {
                if trace {
                    eprintln!(
                        "  [residue-drop] own-boundary residue at ({:.3},{:.3},{:.3}) removed (d {min_d:.2e})",
                        mid.x, mid.y, mid.z
                    );
                }
                return false;
            }
        }
        let on_other_boundary = crate::intersect_residue_split::on_operand_boundary(
            &mid,
            other_brep,
            other_aabbs,
            boundary_gate,
            tolerance,
        );
        if on_other_boundary {
            if trace {
                eprintln!(
                    "  [residue-drop] flush residue at ({:.3},{:.3},{:.3}) removed (on other operand's boundary)",
                    mid.x, mid.y, mid.z
                );
            }
            return false;
        }
        // The other operand is a FINAL body (a boolean input, never a
        // mid-split state): classify with the final-body gates — hole,
        // outer-loop and cylinder/cone trim — so a ray from a void
        // (a bore centre) cannot count phantom hits on a face's
        // surface extension (PK-672).
        let verdict = if owner_is_a {
            crate::classify::point_in_solid_final(&mid, brep_b, aabbs_b)
        } else {
            crate::classify::point_in_solid_final(&mid, brep_a, aabbs_a)
        };
        let keeps = match verdict {
            Answer::Known(PointClassification::Inside) => match (op, owner_is_a) {
                (crate::BoolOperation::Subtraction, true) => false,
                (crate::BoolOperation::Subtraction, false) => true,
                (crate::BoolOperation::Union, _) => false,
                (crate::BoolOperation::Intersection, _) => true,
            },
            Answer::Known(PointClassification::Outside) => match (op, owner_is_a) {
                (crate::BoolOperation::Subtraction, true) => true,
                (crate::BoolOperation::Subtraction, false) => false,
                (crate::BoolOperation::Union, _) => true,
                (crate::BoolOperation::Intersection, _) => false,
            },
            // Boundary: DROP the residue. A residue
            // riding the other operand's boundary is the
            // flush/coincident class, whose topology the boundary
            // machinery already owns — doubling it as a slit
            // self-twins the serve (measured: the half-wiring
            // fixture's deck residue rode the cutter wall plane and
            // its verdict came back OnBoundary). Load-bearing
            // residues sit strictly off the other operand.
            Answer::Known(PointClassification::OnBoundary) => true,
            // Neither to be dropped nor kept unread: declined below.
            Answer::Undecided(reason) => {
                undecided.get_or_insert((mid, reason));
                return true;
            }
        };
        if keeps && trace {
            eprintln!(
                "  [residue-drop] kept-flank residue at ({:.3},{:.3},{:.3}) removed",
                mid.x, mid.y, mid.z
            );
        }
        if !keeps && trace {
            eprintln!(
                "  [residue-keep] A{:?} x B{:?} owner={} at ({:.3},{:.3},{:.3})",
                r.face_a,
                r.face_b,
                if owner_is_a { "A" } else { "B" },
                mid.x,
                mid.y,
                mid.z
            );
        }
        !keeps
    });
    if let Some((point, reason)) = undecided {
        Answer::<()>::Undecided(reason)
            .or_decline(|reason| BoolError::MembershipUndecided { point, reason })?;
    }

    dedupe_same_face_residues(records, tolerance);

    // CLOSURE WITNESS (PK-473): a residue separates nothing the
    // ordinary records do not, unless its chain continues from an
    // ordinary record end the face leaves open. The gate is the graph's
    // junction-adoption distance (`insert_intersection_curves`), so ends
    // meeting here share a node there.
    let gate = tolerance.linear() * 20.0;
    let rows = crate::intersect_residue_witness::retire_unwitnessed_residues(
        records,
        gate,
        |owner_is_a, face, p| {
            let brep = if owner_is_a { brep_a } else { brep_b };
            owner_boundary_distance(brep, face, p, gate) < gate
        },
    );
    if trace {
        for row in rows.iter().filter(|row| row.retired > 0) {
            eprintln!(
                "  [residue-drop] closure witness: {} of {} residues on {} face {:?} retired ({} dangling ordinary ends)",
                row.retired,
                row.retired + row.kept,
                if row.owner_is_a { "A" } else { "B" },
                row.face,
                row.dangling_ends
            );
        }
    }
    Ok(())
}

/// Distance from `p` to `face`'s trim boundary (outer and inner
/// loops), skipping edges whose boxes lie past `cutoff`.
fn owner_boundary_distance(
    brep: &popkern_core::topology::BRep,
    face: FaceHandle,
    p: &popkern_core::geometry::Point3,
    cutoff: f64,
) -> f64 {
    use popkern_core::geometry::curve::CurveEval as _;
    let mut min_d = f64::MAX;
    for eh in crate::clip_endpoint_refine::boundary_edges(brep, face) {
        if crate::clip::edge_box(brep, eh)
            .is_some_and(|b| crate::clip::box_distance(&b, p) >= cutoff.max(min_d))
        {
            continue;
        }
        let Some(c) = brep.edges.get(eh).and_then(|e| e.curve.as_ref()) else {
            continue;
        };
        if let Some(t) =
            (&c.geometry as &dyn popkern_core::geometry::curve::CurveEval).closest_point(p)
        {
            let tc = t.clamp(c.t_start.min(c.t_end), c.t_start.max(c.t_end));
            min_d = min_d.min(c.geometry.point_at(tc).distance_to(p));
        }
    }
    min_d
}

/// CROSS-PAIR residue dedupe (PK-487): different face pairs can each
/// emit a residue of the SAME span onto the SAME owner face — every
/// pair whose windows overlap the stretch subtracts the shared claim
/// independently (measured on the rotated torus × torus union while
/// its containment vote was inverted: one lens span survived as SIX
/// residues across five pairs, four of them partitioning one A-flank;
/// the duplicate single-face edges collided in the graph and the
/// assembly stranded half-claimed sides). A residue partitions only
/// its owner face, so one copy per owner face per span carries the
/// whole partition; a duplicate whose start, mid and end all lie on a
/// surviving same-owner-face residue's polyline (within the marching
/// slop gate) and whose extent is not larger drops. Ties keep the
/// earlier record — deterministic under the intersect stage's stable
/// record order.
fn dedupe_same_face_residues(
    records: &mut Vec<IntersectionRecord>,
    tolerance: &popkern_core::tolerance::Tolerance,
) {
    use popkern_core::geometry::curve::CurveEval as _;
    let trace = popkern_core::trace::trace_enabled("boolean");
    let residue_idx: Vec<usize> = (0..records.len())
        .filter(|&i| records[i].residue_owner_a.is_some())
        .collect();
    if residue_idx.len() < 2 {
        return;
    }
    let owner_face = |r: &IntersectionRecord| -> (bool, FaceHandle) {
        let a = r.residue_owner_a == Some(true);
        (a, if a { r.face_a } else { r.face_b })
    };
    let sample = |r: &IntersectionRecord, f: f64| -> popkern_core::geometry::Point3 {
        let c = &r.curve.curve_3d;
        let (t0, t1) = c.parameter_range();
        c.point_at(t0 + (t1 - t0) * f)
    };
    let extent = |r: &IntersectionRecord| -> f64 {
        sample(r, 0.0)
            .distance_to(&sample(r, 1.0))
            .max(sample(r, 0.0).distance_to(&sample(r, 0.5)))
    };
    // The same endpoint-slop class the consolidation gates use:
    // independent traces of one stretch land within the marching
    // slop, far above linear tolerance and far below any span's
    // extent.
    let mut drop = vec![false; records.len()];
    for (ai, &ia) in residue_idx.iter().enumerate() {
        if drop[ia] {
            continue;
        }
        let gate = (0.05 * extent(&records[ia])).max(tolerance.linear() * 10.0);
        let poly: Vec<popkern_core::geometry::Point3> = (0..=16)
            .map(|k| sample(&records[ia], k as f64 / 16.0))
            .collect();
        let on_poly = |p: &popkern_core::geometry::Point3| -> bool {
            poly.windows(2).any(|w| {
                let ab = w[1] - w[0];
                let len2 = ab.dot(&ab);
                let t = if len2 > 1e-300 {
                    ((*p - w[0]).dot(&ab) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (w[0] + ab * t).distance_to(p) < gate
            })
        };
        for &ib in residue_idx.iter().skip(ai + 1) {
            if drop[ib]
                || owner_face(&records[ia]) != owner_face(&records[ib])
                || extent(&records[ib]) > extent(&records[ia]) + gate
            {
                continue;
            }
            if on_poly(&sample(&records[ib], 0.0))
                && on_poly(&sample(&records[ib], 0.5))
                && on_poly(&sample(&records[ib], 1.0))
            {
                drop[ib] = true;
                if trace {
                    let m = sample(&records[ib], 0.5);
                    eprintln!(
                        "  [residue-drop] cross-pair duplicate at ({:.3},{:.3},{:.3}) removed \
                         (same owner face, covered by pair ({:?},{:?}))",
                        m.x, m.y, m.z, records[ia].face_a, records[ia].face_b
                    );
                }
            }
        }
    }
    let mut it = drop.into_iter();
    records.retain(|_| !it.next().unwrap_or(false));
}

#[cfg(test)]
#[path = "intersect_residue_filter_tests.rs"]
mod tests;

/// Whether `q` lies within `band` of the polyline `pts`, widened by
/// each segment's chord sag under 1/16 sampling (sag ≈ seg²·κ/8).
fn near_polyline(
    q: &popkern_core::geometry::Point3,
    pts: &[popkern_core::geometry::Point3],
    band: f64,
) -> bool {
    pts.windows(2).any(|w| {
        let ab = w[1] - w[0];
        let len2 = ab.dot(&ab);
        let t = if len2 > 0.0 {
            ((*q - w[0]).dot(&ab) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (w[0] + ab * t).distance_to(q) < band + len2.sqrt() * 0.1
    })
}
