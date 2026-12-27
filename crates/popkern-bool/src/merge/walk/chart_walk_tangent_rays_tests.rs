use super::*;

#[test]
fn a_run_crosses_a_circle_where_it_first_reaches_it() {
    let run = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)];
    let at = crossing(&run, 0.5).expect("a crossing");
    assert!((at.0 - 0.5).abs() < 1e-12 && at.1.abs() < 1e-12, "{at:?}");
    assert!(crossing(&run, 2.0).is_none());
}

/// Three rays leaving along one tangent, bending left, straight and
/// right, and one leaving the other way: the tied three are ordered
/// left > straight > right by bearing at the shared radius whatever
/// their tied angles said, and the fourth keeps its angle.
#[test]
fn rays_tied_on_a_tangent_are_ordered_where_they_separate() {
    let arc = |k: f64| -> Vec<(f64, f64)> {
        (0..=20)
            .map(|i| {
                let s = i as f64 * 0.05;
                (s, k * s * s)
            })
            .collect()
    };
    let rays = vec![
        Ray {
            slots: vec![0],
            angle: 0.001,
            in_space: 0.001,
            run: arc(1.0),
        },
        Ray {
            slots: vec![1],
            angle: 0.002,
            in_space: 0.002,
            run: arc(0.0),
        },
        Ray {
            slots: vec![2],
            angle: 0.0015,
            in_space: 0.0015,
            run: arc(-1.0),
        },
        Ray {
            slots: vec![3],
            angle: 3.0,
            in_space: 3.0,
            run: vec![(0.0, 0.0), (-1.0, 0.0)],
        },
    ];
    let mut slots = vec![
        (0.001, true, 10),
        (0.002, true, 11),
        (0.0015, true, 12),
        (3.0, true, 13),
    ];
    let bearing = |d: (f64, f64)| d.1.atan2(d.0).rem_euclid(std::f64::consts::TAU);
    order_group(&[0, 1, 2], &rays, &mut slots, &bearing);
    let (left, straight, right) = (slots[0].0, slots[1].0, slots[2].0);
    assert!(left > straight && straight > right, "{slots:?}");
    assert!(
        (right - 0.001).abs() < 1e-12 && (left - 0.002).abs() < 1e-12,
        "{slots:?}"
    );
    assert_eq!(slots[3].0, 3.0);
}
