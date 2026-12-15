//! Segment indexes over a closed uv polygon, so the same-surface pieces
//! test reads only the segments near a query. A thousandfold scene's
//! trims sample 25 000 to 54 000 uv points per outer loop, and the
//! all-pairs scans took 30 s per face pair in `validate_all`.
//!
//! The indexes only choose candidates. Every predicate is evaluated on
//! the candidates exactly as the brute-force scan evaluates it on all
//! segments, and every segment that could satisfy it is a candidate, so
//! the answers are the same (`uv_segment_index_tests.rs` compares them
//! with the scans on random polygons).

type Uv = (f64, f64);

/// Cells per axis: about one segment per cell, at most 1024.
fn cells_for(n: usize) -> usize {
    ((n as f64).sqrt().ceil() as usize).clamp(1, 1024)
}

/// One axis of a uniform grid over `[lo, hi]`. Bin numbers grow
/// monotonically with the coordinate (a subtraction and a division by
/// a positive constant are monotone in floating point), so an interval
/// `[a, b]` holding `x` has `bin(a) <= bin(x) <= bin(b)`.
#[derive(Clone, Copy)]
struct Axis {
    lo: f64,
    hi: f64,
    width: f64,
    bins: usize,
}

impl Axis {
    fn new(lo: f64, hi: f64, bins: usize) -> Self {
        let span = hi - lo;
        let bins = if span > 0.0 { bins } else { 1 };
        let width = if span > 0.0 { span / bins as f64 } else { 1.0 };
        Self {
            lo,
            hi,
            width,
            bins,
        }
    }

    fn bin(&self, x: f64) -> usize {
        let b = ((x - self.lo) / self.width).floor();
        if b <= 0.0 {
            0
        } else {
            (b as usize).min(self.bins - 1)
        }
    }

    /// The bins an interval covers, or `None` when it misses the axis.
    fn bins_over(&self, a: f64, b: f64) -> Option<(usize, usize)> {
        (b >= self.lo && a <= self.hi).then(|| (self.bin(a), self.bin(b)))
    }
}

/// Bucket lists in one flat array: bucket `k` holds
/// `items[start[k]..start[k + 1]]`.
struct Buckets {
    start: Vec<u32>,
    items: Vec<u32>,
}

impl Buckets {
    /// Puts each segment in every bucket `cover(i)` names; `cover`
    /// calls back once per bucket.
    fn build(
        buckets: usize,
        segments: usize,
        cover: impl Fn(usize, &mut dyn FnMut(usize)),
    ) -> Self {
        let mut count = vec![0u32; buckets + 1];
        for i in 0..segments {
            cover(i, &mut |k| count[k + 1] += 1);
        }
        for k in 0..buckets {
            count[k + 1] += count[k];
        }
        let mut fill = count.clone();
        let mut items = vec![0u32; count[buckets] as usize];
        for i in 0..segments {
            cover(i, &mut |k| {
                items[fill[k] as usize] = i as u32;
                fill[k] += 1;
            });
        }
        Self {
            start: count,
            items,
        }
    }

    fn get(&self, k: usize) -> &[u32] {
        &self.items[self.start[k] as usize..self.start[k + 1] as usize]
    }
}

/// A closed polygon (`poly[i]` to `poly[i + 1]`, the last back to the
/// first) with its segments indexed by v band (winding numbers) and by
/// grid cell (distances and crossings).
pub(super) struct IndexedPolygon<'a> {
    /// The polygon's vertices.
    pub(super) poly: &'a [Uv],
    u: Axis,
    v: Axis,
    bands: Buckets,
    cells: Buckets,
}

impl<'a> IndexedPolygon<'a> {
    /// Indexes `poly`'s segments.
    pub(super) fn new(poly: &'a [Uv]) -> Self {
        let n = poly.len();
        let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
        for q in poly {
            lo = (lo.0.min(q.0), lo.1.min(q.1));
            hi = (hi.0.max(q.0), hi.1.max(q.1));
        }
        if n == 0 {
            (lo, hi) = ((0.0, 0.0), (0.0, 0.0));
        }
        let k = cells_for(n);
        let (u, v) = (Axis::new(lo.0, hi.0, k), Axis::new(lo.1, hi.1, k));
        let seg_box = |i: usize| {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            ((a.0.min(b.0), a.1.min(b.1)), (a.0.max(b.0), a.1.max(b.1)))
        };
        let bands = Buckets::build(v.bins, n, |i, put| {
            let (l, h) = seg_box(i);
            for k in v.bin(l.1)..=v.bin(h.1) {
                put(k);
            }
        });
        let cells = Buckets::build(u.bins * v.bins, n, |i, put| {
            let (l, h) = seg_box(i);
            for r in v.bin(l.1)..=v.bin(h.1) {
                for c in u.bin(l.0)..=u.bin(h.0) {
                    put(r * u.bins + c);
                }
            }
        });
        Self {
            poly,
            u,
            v,
            bands,
            cells,
        }
    }

    /// The segment `i` as its two ends.
    pub(super) fn segment(&self, i: usize) -> (Uv, Uv) {
        (self.poly[i], self.poly[(i + 1) % self.poly.len()])
    }

    /// The segments whose v range may hold `v`: every segment that
    /// straddles the line `v`, each once.
    pub(super) fn band_at(&self, v: f64) -> &[u32] {
        match self.v.bins_over(v, v) {
            Some((k, _)) => self.bands.get(k),
            None => &[],
        }
    }

    /// Whether `f` holds for any segment whose box meets the box
    /// `[lo, hi]` (some segments may be offered more than once).
    pub(super) fn any_near(&self, lo: Uv, hi: Uv, mut f: impl FnMut(usize) -> bool) -> bool {
        let (Some((c0, c1)), Some((r0, r1))) =
            (self.u.bins_over(lo.0, hi.0), self.v.bins_over(lo.1, hi.1))
        else {
            return false;
        };
        (r0..=r1).any(|r| {
            (c0..=c1).any(|c| {
                self.cells
                    .get(r * self.u.bins + c)
                    .iter()
                    .any(|&i| f(i as usize))
            })
        })
    }
}

#[cfg(test)]
#[path = "uv_segment_index_tests.rs"]
mod tests;
