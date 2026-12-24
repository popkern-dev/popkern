//! What naming a result costs beside making it: a plate drilled 64 times,
//! every face, edge and vertex named after each cut, as the feature tree
//! does. A budget of a twentieth of the cutting, measured in one run so a
//! slow machine slows both.

use std::time::{Duration, Instant};

use popkern_bool::{BoolOperation, boolean};
use popkern_core::geometry::{Point3, Transform3, Vec3};
use popkern_core::naming::OperationId;
use popkern_core::naming_from_history::name_from_history;
use popkern_core::topology::BRep;

/// The share of the cutting that naming may take.
const SHARE: f64 = 0.05;

/// Cut 64 holes one after another; what the cuts took, and the naming.
fn drill(plate: &BRep, drills: &[BRep]) -> (Duration, Duration, BRep) {
    let (mut cutting, mut naming) = (Duration::ZERO, Duration::ZERO);
    let mut body = plate.clone();
    for (k, drill) in drills.iter().enumerate() {
        let started = Instant::now();
        let mut cut =
            boolean(BoolOperation::Subtraction, body.clone(), drill.clone()).expect("a hole");
        cutting += started.elapsed();
        let started = Instant::now();
        name_from_history(
            &mut [&mut cut],
            &[&body, drill],
            OperationId(k as u64 + 100),
        );
        naming += started.elapsed();
        body = cut;
    }
    (cutting, naming, body)
}

#[test]
fn naming_costs_a_twentieth_of_the_cutting_at_most() {
    if cfg!(debug_assertions) {
        eprintln!("naming cost: a release measurement, skipped");
        return;
    }
    let corners = [(0.0, 0.0), (0.16, 0.0), (0.16, 0.16), (0.0, 0.16)];
    let corners = corners.map(|(x, y)| Point3::new(x, y, 0.0));
    let mut plate = BRep::prism(&corners, Vec3::Z, 0.01).expect("plate");
    name_from_history(&mut [&mut plate], &[], OperationId(1));
    let drills: Vec<BRep> = (0..64)
        .map(|k| {
            let at = |i: usize| 0.01 + 0.02 * i as f64;
            let to = Transform3::translation(at(k % 8), at(k / 8), -0.01);
            let drill = BRep::cylinder(0.004, 0.03).expect("drill");
            let mut drill = drill.transform(&to).expect("moved");
            name_from_history(&mut [&mut drill], &[], OperationId(k as u64 + 2));
            drill
        })
        .collect();
    let runs: Vec<(Duration, Duration, BRep)> = (0..5).map(|_| drill(&plate, &drills)).collect();
    let body = &runs[0].2;
    assert_eq!(body.faces.len(), 6 + 64);
    assert!(body.faces.values().all(|f| f.name.is_some()));
    let cutting = runs.iter().map(|r| r.0).min().unwrap_or_default();
    let naming = runs.iter().map(|r| r.1).min().unwrap_or_default();
    let share = naming.as_secs_f64() / cutting.as_secs_f64().max(1e-9);
    eprintln!("naming cost: {naming:?} beside {cutting:?} of cutting, {share:.3} (gate {SHARE})");
    assert!(
        share < SHARE,
        "naming takes {share:.3} of the cutting ({naming:?} beside {cutting:?})"
    );
}
