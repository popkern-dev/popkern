//! A fixed table of results, to compare builds by: a native build and the
//! browser's must give the same bits for each row.
//!
//! `bit_table.txt` holds what every build must answer. The native suite
//! compares it here, and popkern live's smoke test in the wasm bundle.

use std::fmt::Write;

use crate::interval::{Interval, PeriodSpan};

/// What the table must read.
pub const EXPECTED: &str = include_str!("bit_table.txt");

/// The table as this build works it out: a row a line, its name and the
/// bits of its numbers.
pub fn bit_table() -> String {
    let mut out = String::new();
    for (name, i) in intervals() {
        // Writing to a string cannot fail.
        let _ = writeln!(
            out,
            "{name} {:016x} {:016x}",
            i.lo().to_bits(),
            i.hi().to_bits()
        );
    }
    out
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

#[cfg(test)]
mod tests {
    #[test]
    fn this_build_answers_the_table() {
        let now = super::bit_table();
        for (now, expected) in now.lines().zip(super::EXPECTED.lines()) {
            assert_eq!(now, expected);
        }
        assert_eq!(now.lines().count(), super::EXPECTED.lines().count());
    }
}
