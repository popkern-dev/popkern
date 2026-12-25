//! A fixed table of results, to compare builds by: a native build and the
//! browser's must give the same bits for each row.
//!
//! `bit_table.txt` holds what every build must answer. The native suite
//! compares it here, and popkern live's smoke test in the wasm bundle.

use std::fmt::Write;

use crate::close_call;
use crate::exact::Exact;
use crate::interval::{Interval, PeriodSpan};
use crate::roots::{Certainty, Roots, real_roots};

/// What the table must read.
pub const EXPECTED: &str = include_str!("bit_table.txt");

/// The table as this build works it out: a row a line, its name and the
/// bits of its numbers.
pub fn bit_table() -> String {
    let mut out = String::new();
    for (name, i) in intervals().into_iter().chain(roots()) {
        // Writing to a string cannot fail.
        let _ = writeln!(
            out,
            "{name} {:016x} {:016x}",
            i.lo().to_bits(),
            i.hi().to_bits()
        );
    }
    for (name, parts) in exact_numbers() {
        let _ = write!(out, "{name}");
        for part in parts {
            let _ = write!(out, " {:016x}", part.to_bits());
        }
        let _ = writeln!(out);
    }
    for (name, told) in close_calls() {
        let _ = writeln!(out, "{name} {told:?}");
    }
    out
}

/// Sums and products with nothing left out, by their parts.
fn exact_numbers() -> Vec<(String, Vec<f64>)> {
    let numbers = [0.1, -1.0 / 3.0, 1e16 + 2.0, 5e-324, 1e-170];
    let mut rows = Vec::new();
    for (k, a) in numbers.into_iter().enumerate() {
        for (j, b) in numbers.into_iter().enumerate() {
            let sum = Exact::new(a) + Exact::new(b);
            let product = Exact::product(a, b) * sum.clone();
            rows.push((format!("sum{k}{j}"), sum.parts().to_vec()));
            rows.push((format!("product{k}{j}"), product.parts().to_vec()));
        }
    }
    rows
}

/// Each close call in plain floats and exactly, over a tie, a step of the
/// last place either way, and clear of it.
fn close_calls() -> Vec<(String, [Option<std::cmp::Ordering>; 2])> {
    let (zero, up) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let far = [3.0, 4.0, 0.0];
    let corners = [zero, [3.0, 0.0, 0.0], far];
    let mut rows = Vec::new();
    for (k, off) in [1.0, 1.0_f64.next_up(), 1.0_f64.next_down(), 1.5]
        .into_iter()
        .enumerate()
    {
        let (reach, high, area) = (5.0 * off, [7.0, 0.1, 0.3 * off], 6.0 * off);
        rows.push((
            format!("distance{k}"),
            [
                close_call::distance_plainly(far, zero, reach),
                close_call::distance_exactly(far, zero, reach),
            ],
        ));
        rows.push((
            format!("height{k}"),
            [
                close_call::plane_distance_plainly(high, zero, up, 0.3),
                close_call::plane_distance_exactly(high, zero, up, 0.3),
            ],
        ));
        rows.push((
            format!("sine{k}"),
            [
                close_call::sine_plainly(far, [1e-7, 0.0, 0.0], 0.8 * off),
                close_call::sine_exactly(far, [1e-7, 0.0, 0.0], 0.8 * off),
            ],
        ));
        rows.push((
            format!("area{k}"),
            [
                close_call::polygon_area_plainly(&corners, area),
                close_call::polygon_area_exactly(&corners, area),
            ],
        ));
    }
    rows
}

/// Each interval operation, on ends that round, ends of either sign, the
/// two zeros and the smallest numbers.
fn intervals() -> Vec<(String, Interval)> {
    let of = Interval::spanning;
    let operands = [
        of(0.1, 0.3),
        of(-0.7, 1.0 / 3.0),
        of(-0.0, 0.0),
        of(5e-324, 1e-310),
        of(-2.708e6, -2.707e6),
        of(1.0, 1.0 + 1e-9),
    ];
    let mut rows = Vec::new();
    for (k, a) in operands.into_iter().enumerate() {
        for (j, b) in operands.into_iter().enumerate() {
            rows.push((format!("add{k}{j}"), a + b));
            rows.push((format!("sub{k}{j}"), a - b));
            rows.push((format!("mul{k}{j}"), a * b));
            rows.push((format!("div{k}{j}"), a / b));
            rows.push((format!("hull{k}{j}"), a.hull(b)));
            if let Some(both) = a.intersect(b) {
                rows.push((format!("both{k}{j}"), both));
            }
        }
        rows.push((format!("neg{k}"), -a));
        rows.push((format!("abs{k}"), a.abs()));
        rows.push((format!("sqr{k}"), a.sqr()));
        rows.push((format!("sqrt{k}"), a.sqrt()));
        rows.push((format!("recip{k}"), a.recip()));
        rows.push((format!("sin{k}"), Interval::sin(a)));
        rows.push((format!("cos{k}"), Interval::cos(a)));
        rows.push((format!("atan{k}"), Interval::atan(a)));
        rows.push((format!("tan{k}"), Interval::tan_point(a.mid())));
        let turn = Interval::spanning(std::f64::consts::TAU, std::f64::consts::TAU.next_up());
        if let PeriodSpan::Within(near) = a.within_period(0.0, turn) {
            rows.push((format!("turn{k}"), near));
        }
    }
    rows
}

/// The roots of equations of each degree: apart, repeated, one step apart
/// and at an end of the window, the kind of each in its name.
fn roots() -> Vec<(String, Interval)> {
    let equations: [&[f64]; 9] = [
        &[-0.3, 0.7],
        &[-2.0, 0.0, 1.0],
        &[1.0, -2.0, 1.0],
        &[1.0, -2.000_000_000_000_1, 1.0],
        &[-0.006, 0.11, -0.6, 1.0],
        &[-1.0, 3.0, -3.0, 1.0],
        &[0.0024, -0.05, 0.35, -1.0, 1.0],
        &[0.0, 0.0, 0.0, 0.0, 0.3],
        &[1e-6, -3e-3, 2.0],
    ];
    let window = Interval::spanning(-1.0, 3.0);
    let mut rows = Vec::new();
    for (k, equation) in equations.into_iter().enumerate() {
        let equation: Vec<Interval> = equation.iter().map(|&c| Interval::point(c)).collect();
        let Ok(Roots::Brackets(found)) = real_roots(&equation, window) else {
            continue;
        };
        for (j, bracket) in found.iter().enumerate() {
            let kind = match bracket.certainty {
                Certainty::Simple => String::from("one"),
                Certainty::Cluster { count, crosses } => format!("{count}{crosses}"),
            };
            rows.push((format!("root{k}{j}{kind}"), bracket.span));
            let place = Interval::point(bracket.place(&equation));
            rows.push((format!("place{k}{j}"), place));
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    /// Writes the table again, after a deliberate change to it.
    #[test]
    #[ignore = "rewrites bit_table.txt"]
    fn write_the_table() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/src/bit_table.txt");
        std::fs::write(path, super::bit_table()).unwrap_or_else(|e| panic!("{e}"));
    }

    #[test]
    fn this_build_answers_the_table() {
        let now = super::bit_table();
        for (now, expected) in now.lines().zip(super::EXPECTED.lines()) {
            assert_eq!(now, expected);
        }
        assert_eq!(now.lines().count(), super::EXPECTED.lines().count());
    }
}
