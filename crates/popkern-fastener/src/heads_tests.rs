use super::*;
use popkern_bool::{PointClassification, face_bounding_boxes, point_in_solid_final};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn params(d: &str, head: HeadStyle, drive: HeadDrive) -> ScrewParams {
    ScrewParams {
        spec: ThreadSpec::parse(d).expect("thread").in_length_unit(1.0),
        length: 12.0,
        thread_length: None,
        head,
        drive,
        tip_chamfer: true,
        cosmetic_thread: true,
    }
}

fn classify(body: &BRep, p: Point3) -> PointClassification {
    point_in_solid_final(&p, body, &face_bounding_boxes(body), &tol()).expect("classification")
}

const HEADS: [HeadStyle; 5] = [
    HeadStyle::Hex,
    HeadStyle::Socket,
    HeadStyle::Countersunk,
    HeadStyle::Pan,
    HeadStyle::Button,
];

/// Every head with its standard drive, none, and a Torx: a valid solid
/// whose axis just above the recess floor is open (nine tenths of the
/// depth down: a shank reaching into the recess would fill it there)
/// and, without a recess, material just under the top.
#[test]
fn every_head_takes_every_drive() {
    let torx = HeadDrive::Recess {
        drive: DriveSpec::parse("T20").expect("T20").in_length_unit(1.0),
        depth: None,
    };
    for head in HEADS {
        for drive in [HeadDrive::Standard, HeadDrive::Plain, torx] {
            let p = params("M5", head, drive);
            let body = screw(&p, tol()).unwrap_or_else(|e| panic!("{head:?} {drive:?}: {e}"));
            assert!(
                body.validate().is_ok(),
                "{head:?} {drive:?}: {:?}",
                body.validate()
            );
            let top = blank(&p, tol()).expect("blank").top;
            let depth = match (head, drive) {
                (HeadStyle::Socket, HeadDrive::Standard) => {
                    Some(0.55 * p.spec.iso_socket_head().height)
                }
                _ => recess(&p.spec, head, drive).expect("drive").map(|(_, d)| d),
            };
            let (probe, want) = match depth {
                Some(d) => (top + 0.9 * d, PointClassification::Outside),
                None => (top + 0.3, PointClassification::Inside),
            };
            let at = Point3::new(0.0, 0.0, probe);
            assert_eq!(classify(&body, at), want, "{head:?} {drive:?} at {at:?}");
        }
    }
}

/// The socket head's standard drive is the socket it always had.
#[test]
fn the_socket_heads_standard_drive_is_its_own_socket() {
    let p = params("M5", HeadStyle::Socket, HeadDrive::Standard);
    let ours = screw(&p, tol()).expect("screw");
    let before = builders::socket_cap_screw(
        &builders::SocketCapParams {
            spec: p.spec.clone(),
            length: p.length,
            thread_length: None,
            tip_chamfer: true,
            cosmetic_thread: true,
        },
        tol(),
    )
    .expect("socket cap");
    let points = |b: &BRep| {
        let mut v: Vec<_> = b
            .vertices
            .values()
            .map(|v| [v.position.x, v.position.y, v.position.z].map(f64::to_bits))
            .collect();
        v.sort();
        v
    };
    assert_eq!(points(&ours), points(&before));
}

/// A recess as deep as the head declines, naming the depth.
#[test]
fn a_recess_through_the_head_declines() {
    let deep = HeadDrive::Recess {
        drive: DriveSpec::parse("T20").expect("T20").in_length_unit(1.0),
        depth: Some(4.0),
    };
    let e = screw(&params("M5", HeadStyle::Pan, deep), tol()).expect_err("too deep");
    assert!(
        matches!(
            e,
            FastenerError::InvalidSpec {
                field: "drive depth",
                ..
            }
        ),
        "{e}"
    );
}

/// Sizes the tables do not hold decline what needs them, and only that.
#[test]
fn untabulated_sizes_decline_what_needs_a_table() {
    for (d, head) in [("M12", HeadStyle::Pan), ("M2", HeadStyle::Button)] {
        let e = screw(&params(d, head, HeadDrive::Plain), tol()).expect_err("no row");
        assert!(
            matches!(
                e,
                FastenerError::InvalidSpec {
                    field: "major_diameter",
                    ..
                }
            ),
            "{d} {head:?}: {e}"
        );
    }
    let mut standard = params("M20", HeadStyle::Countersunk, HeadDrive::Standard);
    standard.length = 60.0;
    let e = screw(&standard, tol()).expect_err("no socket row");
    assert!(
        matches!(
            e,
            FastenerError::InvalidSpec {
                field: "major_diameter",
                ..
            }
        ),
        "{e}"
    );
    let mut plain = params("M20", HeadStyle::Countersunk, HeadDrive::Plain);
    plain.length = 60.0;
    assert!(
        screw(&plain, tol()).is_ok(),
        "a plain head needs no socket row"
    );
}
