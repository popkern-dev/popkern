use super::IndexedPolygon;

/// A unit square's v band at a height holds its two vertical sides, and
/// a height off the square holds nothing.
#[test]
fn a_band_holds_the_segments_straddling_its_line() {
    let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let index = IndexedPolygon::new(&square);
    let mut band: Vec<u32> = index.band_at(0.5).to_vec();
    band.sort_unstable();
    band.dedup();
    for i in [1u32, 3] {
        assert!(band.contains(&i), "side {i} missing from {band:?}");
    }
    assert!(index.band_at(2.0).is_empty());
    assert!(index.band_at(-0.5).is_empty());
}

/// A query box offers every segment whose box meets it, even one the
/// query only touches at its boundary, and nothing off the polygon.
#[test]
fn a_query_box_offers_every_segment_it_meets() {
    let poly: Vec<(f64, f64)> = (0..400)
        .map(|i| {
            let t = std::f64::consts::TAU * i as f64 / 400.0;
            (t.cos(), t.sin())
        })
        .collect();
    let index = IndexedPolygon::new(&poly);
    for i in 0..poly.len() {
        let (a, _) = index.segment(i);
        let mut seen = false;
        index.any_near(a, a, |j| {
            seen |= j == i;
            false
        });
        assert!(seen, "segment {i} not offered at its own start");
    }
    assert!(!index.any_near((5.0, 5.0), (6.0, 6.0), |_| true));
}
