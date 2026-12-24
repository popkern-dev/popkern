use super::*;

/// Deterministic xorshift.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    /// Whole, from `-most` to `most`.
    fn whole(&mut self, most: i64) -> i64 {
        ((self.next() >> 5) % (2 * most as u64 + 1)) as i64 - most
    }
}

/// An equation known exactly: whole coefficients of a whole variable,
/// `x = k / 2^places`.
struct Known {
    coefficients: Vec<i64>,
    /// Each with its multiplicity.
    roots: Vec<(i64, usize)>,
    places: i32,
}

fn times(a: &[i64], b: &[i64]) -> Vec<i64> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, a) in a.iter().enumerate() {
        for (j, b) in b.iter().enumerate() {
            out[i + j] += a * b;
        }
    }
    out
}

impl Known {
    /// Roots up to 2^12 apart from one another in size, often equal or one
    /// step apart, some pairs lifted off zero. Every coefficient is a whole
    /// number under 2^53, so a float holds it.
    fn random(rng: &mut Rng) -> Known {
        let degree = 1 + (rng.next() >> 9) as usize % MAX_DEGREE;
        let mut coefficients = vec![1 + rng.whole(3).abs()];
        let mut roots: Vec<(i64, usize)> = Vec::new();
        let mut add = |root: i64| match roots.iter_mut().find(|(r, _)| *r == root) {
            Some((_, times)) => *times += 1,
            None => roots.push((root, 1)),
        };
        let mut last = rng.whole(2000);
        while coefficients.len() <= degree {
            last = match (rng.next() >> 7) % 4 {
                0 => last,
                1 => last + rng.whole(2),
                _ => rng.whole(2000),
            };
            let room = degree + 1 - coefficients.len();
            if room >= 2 && (rng.next() >> 7).is_multiple_of(4) {
                // Never zero: a pair of roots that are not real.
                let above = 1 + rng.whole(20).abs();
                coefficients = times(&coefficients, &[last * last + above, -2 * last, 1]);
            } else {
                coefficients = times(&coefficients, &[-last, 1]);
                add(last);
            }
        }
        // Sizes from millionths to thousands.
        let places = 21 - (rng.next() >> 7) as i32 % 21;
        Known {
            coefficients,
            roots,
            places,
        }
    }

    fn root(&self, k: usize) -> f64 {
        self.roots[k].0 as f64 * 2.0_f64.powi(-self.places)
    }

    /// The coefficients in `x`, exact: powers of two.
    fn equation(&self) -> Vec<Interval> {
        let scaled = self.coefficients.iter().enumerate();
        scaled
            .map(|(k, &c)| Interval::point(c as f64 * 2.0_f64.powi(self.places * k as i32)))
            .collect()
    }

    /// What is wrong with an answer over `window`, in which every root is.
    fn fault(&self, found: &[Bracket]) -> Option<String> {
        for k in 0..self.roots.len() {
            if !found.iter().any(|b| b.span.contains(self.root(k))) {
                return Some(format!("root {} is lost", self.root(k)));
            }
        }
        for (b, next) in found.iter().zip(found.iter().skip(1)) {
            if b.span.hi() > next.span.lo() {
                return Some(format!("{b:?} and {next:?} out of order"));
            }
        }
        for b in found {
            let held = (0..self.roots.len()).filter(|&k| b.span.contains(self.root(k)));
            let held: usize = held.map(|k| self.roots[k].1).sum();
            let right = match b.certainty {
                Certainty::Simple => held == 1,
                Certainty::Cluster { count, crosses } => {
                    held <= count && count < self.coefficients.len() && (!crosses || held > 0)
                }
            };
            if !right {
                return Some(format!("{b:?} holds {held}"));
            }
        }
        None
    }
}

fn brackets(coefficients: &[Interval], window: Interval) -> Vec<Bracket> {
    match real_roots(coefficients, window) {
        Ok(Roots::Brackets(found)) => found,
        other => panic!("{other:?}"),
    }
}

fn points(coefficients: &[f64]) -> Vec<Interval> {
    coefficients.iter().map(|&c| Interval::point(c)).collect()
}

/// 200,000 equations with their roots known exactly, many repeated or a
/// step apart, of sizes 1e-6 to 1e3: none is lost, none is miscounted,
/// none runs out of pieces.
#[test]
fn generated_equations_are_solved() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let (mut simple, mut clusters, mut widest) = (0, 0, 0.0_f64);
    for n in 0..200_000 {
        let known = Known::random(&mut rng);
        let size = 2100.0 * 2.0_f64.powi(-known.places);
        // Sometimes a root is an end of the window.
        let ends = known
            .roots
            .iter()
            .map(|&(r, _)| r as f64 * 2.0_f64.powi(-known.places));
        let window = if n % 3 == 0 && !known.roots.is_empty() {
            let (lo, hi) = (
                ends.clone().fold(size, f64::min),
                ends.fold(-size, f64::max),
            );
            Interval::spanning(lo, hi)
        } else {
            Interval::spanning(-size, 1.1 * size)
        };
        let equation = known.equation();
        let found = brackets(&equation, window);
        let fault = known.fault(&found);
        assert!(
            fault.is_none(),
            "{:?} {:?} / 2^{} in {window:?}: {fault:?} {found:#?}",
            known.coefficients,
            known.roots,
            known.places
        );
        for b in found {
            if b.certainty == Certainty::Simple {
                simple += 1;
                widest = widest.max(b.span.width() / size);
            } else {
                clusters += 1;
            }
        }
    }
    eprintln!("simple {simple} clusters {clusters} widest {widest:e}");
    assert!(simple > 100_000 && clusters > 20_000, "{simple} {clusters}");
    assert!(widest < 1e-3, "{widest:e}");
}

/// A cluster of `count` round `at`, no wider than `width`.
fn is_cluster(found: &[Bracket], at: f64, count: usize, width: f64) -> bool {
    found.iter().any(|b| {
        let right = matches!(b.certainty, Certainty::Cluster { count: n, .. } if n == count);
        right && b.span.contains(at) && b.span.width() < width
    })
}

/// The cases the solvers this one replaced got wrong: fixed cut-offs made
/// for sizes near one lost millimetre roots and found one that is not
/// there, and a scan for changes of sign cannot see a touch.
#[test]
fn small_and_repeated_roots_are_told() {
    let window = Interval::spanning(-10.0, 10.0);
    // 0.001, 0.002 and 0.003: only 0.002 came back.
    let millimetres = points(&[-6e-9, 1.1e-5, -6e-3, 1.0]);
    let found = brackets(&millimetres, window);
    assert_eq!(found.len(), 3, "{found:?}");
    for (b, root) in found.iter().zip([1e-3, 2e-3, 3e-3]) {
        assert!(b.certainty == Certainty::Simple && (b.span.mid() - root).abs() < 1e-12);
    }
    // x^2 + (4e-7)^2: a double root at zero came back.
    assert!(brackets(&points(&[1.6e-13, 0.0, 1.0]), window).is_empty());
    // 1, 1, 2, 3: the pair came back as two roots, with no word that they
    // may be one.
    let found = brackets(&points(&[6.0, -17.0, 17.0, -7.0, 1.0]), window);
    assert!(
        found.len() == 3 && is_cluster(&found, 1.0, 2, 1e-6),
        "{found:?}"
    );
    for (count, equation) in [
        (3, points(&[-8.0, 12.0, -6.0, 1.0])),
        (4, points(&[16.0, -32.0, 24.0, -8.0, 1.0])),
    ] {
        let found = brackets(&equation, window);
        assert!(
            found.len() == 1 && is_cluster(&found, 2.0, count, 1e-2),
            "{found:?}"
        );
    }
}

/// Coefficients that are not known exactly: the equation may just touch
/// zero, just cross it or just miss.
#[test]
fn a_rounded_equation_says_it_cannot_tell() {
    let near = |c: f64| Interval::spanning(c * (1.0 - 1e-15), c * (1.0 + 1e-15));
    let found = brackets(
        &[near(1.0), near(-2.0), near(1.0)],
        Interval::spanning(0.0, 3.0),
    );
    assert!(
        found.len() == 1 && is_cluster(&found, 1.0, 2, 1e-6),
        "{found:?}"
    );
    let zero = Interval::spanning(-1e-20, 1e-20);
    let window = Interval::spanning(0.0, 1.0);
    assert_eq!(real_roots(&[zero, zero], window), Ok(Roots::Everywhere));
    // Nearly flat: one root at most, somewhere, perhaps outside.
    let found = brackets(&[zero, Interval::point(1e-21)], window);
    let [only] = found[..] else {
        panic!("{found:?}")
    };
    assert_eq!(
        only.certainty,
        Certainty::Cluster {
            count: 1,
            crosses: false
        }
    );
}

/// A leading coefficient that may be zero sends a root far away; in a
/// window it is no trouble.
#[test]
fn a_root_far_outside_the_window_is_no_trouble() {
    let tiny = Interval::spanning(-1e-18, 1e-18);
    let equation = [Interval::point(-0.5), Interval::point(1.0), tiny];
    let found = brackets(&equation, Interval::spanning(0.0, 1.0));
    assert!(found.len() == 1 && found[0].certainty == Certainty::Simple);
    assert!(found[0].span.contains(0.5) && found[0].span.width() < 1e-15);
    assert_eq!(window_of_every_root(&equation), None);
    let every = window_of_every_root(&points(&[6.0, -17.0, 17.0, -7.0, 1.0]));
    assert!(every.is_some_and(|w| w.contains(3.0) && w.hi() < 20.0));
}

/// The control: halves that do not share the place they were split at lose
/// the root that sits there.
#[test]
fn a_splitter_that_drops_its_place_loses_a_root() {
    // 0.25, 1 and 1.75, the second in the middle of the window.
    let equation = points(&[-0.4375, 2.4375, -3.0, 1.0]);
    let window = Interval::spanning(0.0, 2.0);
    let found = |split: &dyn Fn(Interval) -> Option<(Interval, Interval)>| {
        let equation = &equation;
        let search = Search {
            equation,
            window,
            split,
        };
        search.run().map(|found| found.len())
    };
    assert_eq!(found(&|piece| piece.split_at(piece.mid())), Ok(3));
    let late = |piece: Interval| {
        let left = Interval::try_new(piece.lo(), piece.mid()).ok()?;
        Some((
            left,
            Interval::try_new(piece.mid() + 1e-9, piece.hi()).ok()?,
        ))
    };
    let early = |piece: Interval| {
        let left = Interval::try_new(piece.lo(), piece.mid() - 1e-9).ok()?;
        Some((left, late(piece)?.1))
    };
    assert_eq!(found(&late), Ok(3), "the left half still holds it");
    assert_eq!(found(&early), Ok(2));
}

#[test]
fn what_is_no_equation_says_why() {
    let window = Interval::spanning(0.0, 1.0);
    let degree = |coefficients| Err(RootError::Degree { coefficients });
    assert_eq!(real_roots(&[], window), degree(0));
    assert_eq!(real_roots(&points(&[1.0; 6]), window), degree(6));
    let unbounded = [Interval::ENTIRE, Interval::point(1.0)];
    assert_eq!(real_roots(&unbounded, window), Err(RootError::Unbounded));
    let line = points(&[1.0, 1.0]);
    assert_eq!(
        real_roots(&line, Interval::ENTIRE),
        Err(RootError::Unbounded)
    );
}

/// Roots that gather in one place are answered at it, far closer than
/// their bracket is wide.
#[test]
fn a_cluster_is_answered_where_it_gathers() {
    let at = 0.7;
    let known: [&[f64]; 3] = [
        &[at * at, -2.0 * at, 1.0],
        &[-at * at * at, 3.0 * at * at, -3.0 * at, 1.0],
        &[at.powi(4), -4.0 * at.powi(3), 6.0 * at * at, -4.0 * at, 1.0],
    ];
    for equation in known {
        let equation = points(equation);
        let found = brackets(&equation, Interval::spanning(-1.0, 2.0));
        assert_eq!(found.len(), 1, "{found:?}");
        let place = found[0].place(&equation);
        assert!((place - at).abs() < 1e-15, "{place} in {:?}", found[0]);
        assert!(found[0].span.width() > 1e-9);
    }
}
