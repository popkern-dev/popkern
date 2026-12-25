use super::*;
use crate::attempt::with_forced_decline;
use crate::decision;

const ORIGIN: Point3 = Point3 {
    x: 0.0,
    y: 0.0,
    z: 0.0,
};

/// A direction at `tilt` from the z axis.
fn tilted(tilt: f64) -> Vec3 {
    Vec3::new(tilt.psin(), 0.0, tilt.pcos())
}

/// The answer, and what its climb wrote.
fn asked<T>(question: impl FnOnce() -> T) -> (T, Vec<String>) {
    let (answer, log) = decision::record(question);
    (answer, log.rendered())
}

const PLAIN: (&str, &str) = ("close call", "plain arithmetic");
const EXACT: (&str, &str) = ("close call", "exact arithmetic");
const ENCLOSED: (&str, &str) = ("close call", "interval arithmetic");

/// Every rung in turn. One test, as a forced decline reaches every thread.
#[test]
fn each_rung_tells_what_the_one_before_cannot() {
    let far = Point3::new(3.0, 4.0, 0.0);

    // Plain: clear, and leaves no record.
    let (told, log) = asked(|| distance_against(&far, &ORIGIN, 5.1));
    assert_eq!(told, Answer::Known(Ordering::Less));
    assert!(log.is_empty(), "{log:?}");

    // Exact: a tie is one.
    let (told, log) = asked(|| distance_against(&far, &ORIGIN, 5.0));
    assert_eq!(told, Answer::Known(Ordering::Equal));
    assert_eq!(
        log,
        [
            "Climb close call: plain arithmetic declined (closer than its rounding); exact arithmetic served"
        ]
    );

    // Undecided: no number says.
    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
    let (told, log) = asked(|| closer_than(&nowhere, &ORIGIN, 1e-8));
    assert!(matches!(
        told,
        Answer::Undecided(UndecidedReason::WithinRounding { .. })
    ));
    assert_eq!(log.len(), 1, "{log:?}");
    let still = sine_against(&Vec3::new(0.0, 0.0, 0.0), &Vec3::Z, 1e-8);
    assert!(still.known().is_none(), "nothing has no direction");

    // Enclosed: a section whose measure a plain float cannot place.
    let (half_angle, band) = (0.5_f64, 1e-8);
    let measure = |tilt: f64| {
        let across = tilted(tilt).dot(&Vec3::Z);
        4.0 * half_angle.pcos().powi(2) * (across.powi(2) - half_angle.psin().powi(2))
    };
    // Bisected to the edge of the band, then some units of rounding off.
    let (mut low, mut high) = (0.0, 1.5);
    for _ in 0..80 {
        let mid = 0.5 * (low + high);
        if measure(mid) > band {
            low = mid;
        } else {
            high = mid;
        }
    }
    let kind = |tilt| conic_kind(&tilted(tilt), &Vec3::Z, half_angle, band);
    let (told, log) = asked(|| kind(low - 1.2e-15));
    assert_eq!(told, Answer::Known(ConicKind::Ellipse), "{log:?}");
    assert!(log[0].contains("interval arithmetic served"), "{log:?}");
    let (told, log) = asked(|| kind(low));
    assert!(told.known().is_none(), "{log:?}");

    // A clear answer is the same from every rung.
    with_forced_decline(&[PLAIN], || {
        let (told, log) = asked(|| distance_against(&far, &ORIGIN, 5.1));
        assert_eq!(told, Answer::Known(Ordering::Less));
        assert!(log[0].contains("exact arithmetic served"), "{log:?}");
        assert_eq!(kind(0.3), Answer::Known(ConicKind::Ellipse));
        assert_eq!(kind(1.4), Answer::Known(ConicKind::Hyperbola));
    });
    with_forced_decline(&[PLAIN, EXACT, ENCLOSED], || {
        assert!(distance_against(&far, &ORIGIN, 5.1).known().is_none());
        assert!(kind(0.3).known().is_none());
    });
}

#[test]
fn every_question_reads_its_own_limit() {
    let up = Point3::new(7.0, -3.0, 0.25);
    let less = Answer::Known(Ordering::Less);
    let equal = Answer::Known(Ordering::Equal);
    let greater = Answer::Known(Ordering::Greater);
    assert_eq!(plane_distance_against(&up, &ORIGIN, &Vec3::Z, 0.3), less);
    assert_eq!(plane_distance_against(&up, &ORIGIN, &Vec3::Z, 0.25), equal);
    assert_eq!(plane_distance_against(&up, &ORIGIN, &Vec3::Z, 0.2), greater);
    // However short the directions are.
    let short = Vec3::new(1e-12, 1e-19, 0.0);
    assert_eq!(
        sine_against(&short, &(Vec3::new(1e-9, 0.0, 0.0)), 1e-6),
        less
    );
    assert_eq!(
        sine_against(&short, &(Vec3::new(1e-9, 0.0, 0.0)), 1e-8),
        greater
    );
    let corners = [
        ORIGIN,
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(3.0, 4.0, 0.0),
    ];
    assert_eq!(polygon_area_against(&corners, 6.0), equal);
    assert_eq!(polygon_area_against(&corners, 5.9), greater);
}

#[test]
fn a_plane_cuts_the_conic_its_tilt_says() {
    // Along a ruling the plane's normal stands a quarter turn from it.
    let half_angle = 0.4;
    let ruling = std::f64::consts::FRAC_PI_2 - half_angle;
    for (tilt, kind) in [
        (0.0, ConicKind::Ellipse),
        (ruling - 1e-6, ConicKind::Ellipse),
        (ruling, ConicKind::Parabola),
        (ruling + 1e-6, ConicKind::Hyperbola),
        (std::f64::consts::FRAC_PI_2, ConicKind::Hyperbola),
    ] {
        for normal in [tilted(tilt), -tilted(tilt)] {
            let told = conic_kind(&normal, &Vec3::Z, half_angle, 1e-8);
            assert_eq!(told, Answer::Known(kind), "{tilt}");
        }
    }
}
