//! Drive styles, their governing sizes and their designations.

use serde::{Deserialize, Serialize};

use super::sizes;
use crate::FastenerError;

/// A screw drive style. Each is sized by one governing dimension
/// ([`DriveStyle::size_meaning`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DriveStyle {
    /// A straight slot for a flat blade.
    Slotted,
    /// Phillips cross (ISO 4757 type H).
    Phillips,
    /// Pozidriv cross with ribs between its wings (ISO 4757 type Z).
    Pozidriv,
    /// Hex socket (Allen).
    Hex,
    /// Two hexes a twelfth of a turn apart.
    DoubleHex,
    /// Square socket (Robertson).
    Square,
    /// Triangle socket (TA).
    Triangle,
    /// Three squares a twelfth of a turn apart (XZN).
    TripleSquare,
    /// Hexalobular socket (Torx, ISO 10664).
    Torx,
    /// Five-lobed socket.
    Pentalobe,
    /// Three-winged pointed recess (Y-type).
    TriPoint,
    /// Three slots set off the centre.
    TriWing,
    /// Four slots set off the centre.
    TorqSet,
    /// Two round holes (snake-eye).
    Spanner,
}

impl DriveStyle {
    /// Every style, in the order documentation lists them.
    pub const ALL: [DriveStyle; 14] = [
        DriveStyle::Slotted,
        DriveStyle::Phillips,
        DriveStyle::Pozidriv,
        DriveStyle::Hex,
        DriveStyle::DoubleHex,
        DriveStyle::Square,
        DriveStyle::Triangle,
        DriveStyle::TripleSquare,
        DriveStyle::Torx,
        DriveStyle::Pentalobe,
        DriveStyle::TriPoint,
        DriveStyle::TriWing,
        DriveStyle::TorqSet,
        DriveStyle::Spanner,
    ];

    /// The script spelling.
    pub fn spelling(self) -> &'static str {
        match self {
            DriveStyle::Slotted => "slotted",
            DriveStyle::Phillips => "phillips",
            DriveStyle::Pozidriv => "pozidriv",
            DriveStyle::Hex => "hex",
            DriveStyle::DoubleHex => "double_hex",
            DriveStyle::Square => "square",
            DriveStyle::Triangle => "triangle",
            DriveStyle::TripleSquare => "triple_square",
            DriveStyle::Torx => "torx",
            DriveStyle::Pentalobe => "pentalobe",
            DriveStyle::TriPoint => "tri_point",
            DriveStyle::TriWing => "tri_wing",
            DriveStyle::TorqSet => "torq_set",
            DriveStyle::Spanner => "spanner",
        }
    }

    /// The style a script spelling names.
    pub fn from_spelling(word: &str) -> Option<DriveStyle> {
        DriveStyle::ALL.into_iter().find(|s| s.spelling() == word)
    }

    /// What the governing size measures.
    pub fn size_meaning(self) -> &'static str {
        match self {
            DriveStyle::Slotted => "blade width (the slot's length)",
            DriveStyle::Phillips | DriveStyle::Pozidriv | DriveStyle::TriPoint => "blade diameter",
            DriveStyle::Hex
            | DriveStyle::DoubleHex
            | DriveStyle::Square
            | DriveStyle::TripleSquare => "width across flats",
            DriveStyle::Triangle => "triangle height",
            DriveStyle::Torx | DriveStyle::Pentalobe => "diameter across the lobes",
            DriveStyle::TriWing | DriveStyle::TorqSet => "diameter across the wings",
            DriveStyle::Spanner => "distance between the hole centres",
        }
    }

    /// What the secondary width measures, for the styles that have one.
    pub fn width_meaning(self) -> Option<&'static str> {
        match self {
            DriveStyle::Slotted => Some("blade thickness (the slot's width)"),
            DriveStyle::TriWing | DriveStyle::TorqSet => Some("wing width"),
            DriveStyle::Spanner => Some("hole diameter"),
            _ => None,
        }
    }

    /// Whether the style is also made with a tamper-resistant centre pin.
    pub fn takes_pin(self) -> bool {
        matches!(self, DriveStyle::Hex | DriveStyle::Torx)
    }
}

/// A screw drive: style, governing size, and what the style lets vary.
/// Lengths are in model units; `millimetre` scales the size tables.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DriveSpec {
    /// The style.
    pub style: DriveStyle,
    /// The governing size ([`DriveStyle::size_meaning`]).
    pub size: f64,
    /// The secondary width ([`DriveStyle::width_meaning`]); `None` takes
    /// the table's or the style's proportion.
    pub width: Option<f64>,
    /// Leave a tamper-resistant pin standing in the middle.
    pub pin: bool,
    /// Model units per millimetre.
    pub millimetre: f64,
}

impl DriveSpec {
    /// A drive of `style` and governing `size`, in model units (metres:
    /// a millimetre is `millimetre` of them, [`crate::METRES_PER_MM`]).
    pub fn new(style: DriveStyle, size: f64) -> DriveSpec {
        DriveSpec {
            style,
            size,
            width: None,
            pin: false,
            millimetre: crate::METRES_PER_MM,
        }
    }

    /// Set the secondary width.
    pub fn with_width(mut self, width: f64) -> DriveSpec {
        self.width = Some(width);
        self
    }

    /// Leave a tamper-resistant centre pin.
    pub fn with_pin(mut self) -> DriveSpec {
        self.pin = true;
        self
    }

    /// The depth a recess of this drive takes when none is given (its
    /// deepest point below the surface), about what the common screw
    /// standards give the style.
    pub fn usual_depth(&self) -> f64 {
        super::bit::default_depth(self)
    }

    /// This drive with its lengths expressed in another unit,
    /// `units_per_millimetre` of them to the millimetre.
    pub fn in_length_unit(self, units_per_millimetre: f64) -> DriveSpec {
        // Back to millimetres first, then out: a designation's published
        // size reads back exactly (4.5 mm held as metres reads 4.5).
        let rescale = |v: f64| crate::rescale_length(v, self.millimetre, units_per_millimetre);
        DriveSpec {
            size: rescale(self.size),
            width: self.width.map(rescale),
            millimetre: units_per_millimetre,
            ..self
        }
    }

    /// Set the model units one millimetre spans.
    pub fn with_millimetre(mut self, millimetre: f64) -> DriveSpec {
        self.millimetre = millimetre;
        self
    }

    /// Parse a designation (read in millimetres, held in metres): `"PH2"`, `"PZ2"`, `"T25"`,
    /// `"TR25"` (with pin), `"H5"`, `"SQ2"`, `"SL5.5"`, `"SL1.0x5.5"`
    /// (thickness × width), `"TA20"`, `"P5"`.
    ///
    /// # Errors
    ///
    /// [`FastenerError::UnknownDesignation`] naming the sizes the style
    /// has.
    pub fn parse(designation: &str) -> Result<DriveSpec, FastenerError> {
        Self::parse_mm(designation).map(|d| {
            DriveSpec {
                millimetre: 1.0,
                ..d
            }
            .in_length_unit(crate::METRES_PER_MM)
        })
    }

    /// [`DriveSpec::parse`] with lengths left in millimetres.
    fn parse_mm(designation: &str) -> Result<DriveSpec, FastenerError> {
        let text = designation.trim().to_ascii_uppercase();
        let split = text
            .find(|c: char| !c.is_ascii_alphabetic())
            .unwrap_or(text.len());
        let (prefix, rest) = text.split_at(split);
        let fail = |detail: String| FastenerError::UnknownDesignation {
            designation: designation.to_string(),
            detail,
        };
        let number = |what: &str| -> Result<f64, FastenerError> {
            rest.parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v > 0.0)
                .ok_or_else(|| fail(format!("'{prefix}' takes {what}")))
        };
        match prefix {
            "PH" | "PZ" => {
                let style = match prefix {
                    "PH" => DriveStyle::Phillips,
                    _ => DriveStyle::Pozidriv,
                };
                let row = rest
                    .parse::<usize>()
                    .ok()
                    .and_then(|i| sizes::PHILLIPS.get(i))
                    .ok_or_else(|| fail(format!("{prefix} sizes are 0 to 4")))?;
                Ok(DriveSpec::new(style, row.blade))
            }
            "T" | "TR" | "TX" => {
                let row = rest
                    .parse::<u32>()
                    .ok()
                    .and_then(|n| sizes::TORX.iter().find(|r| r.0 == n))
                    .ok_or_else(|| {
                        let known: Vec<String> =
                            sizes::TORX.iter().map(|r| r.0.to_string()).collect();
                        fail(format!("Torx sizes are {}", known.join(", ")))
                    })?;
                let spec = DriveSpec::new(DriveStyle::Torx, row.1);
                Ok(if prefix == "TR" {
                    spec.with_pin()
                } else {
                    spec
                })
            }
            "H" | "HEX" => Ok(DriveSpec::new(
                DriveStyle::Hex,
                number("a width across flats in millimetres")?,
            )),
            "SQ" | "R" => named(sizes::SQUARE, rest)
                .map(|s| DriveSpec::new(DriveStyle::Square, s))
                .ok_or_else(|| fail("square sizes are 00, 0, 1, 2, 3, 4".into())),
            "P" => named(sizes::PENTALOBE, rest)
                .map(|s| DriveSpec::new(DriveStyle::Pentalobe, s))
                .ok_or_else(|| fail("pentalobe sizes with a known width are P2, P5 and P6".into())),
            "TA" => Ok(DriveSpec::new(
                DriveStyle::Triangle,
                number("ten times the triangle's height in millimetres")? / 10.0,
            )),
            "SL" => {
                let Some((thickness, width)) = rest.split_once('X') else {
                    return Ok(DriveSpec::new(
                        DriveStyle::Slotted,
                        number("a blade width, or thickness x width")?,
                    ));
                };
                match (thickness.parse::<f64>(), width.parse::<f64>()) {
                    (Ok(t), Ok(w)) if t > 0.0 && w > t && w.is_finite() => {
                        Ok(DriveSpec::new(DriveStyle::Slotted, w).with_width(t))
                    }
                    _ => Err(fail("a slot is thickness x width, the width larger".into())),
                }
            }
            _ => Err(fail(
                "expected PH2, PZ2, T25, TR25 (with pin), H5, SQ2, SL5.5, SL1.0x5.5, TA20 or \
                 P5; the other styles take a style and a size"
                    .into(),
            )),
        }
    }

    /// The secondary width in model units, where the style has one.
    pub(super) fn resolved_width(&self) -> f64 {
        self.width.unwrap_or_else(|| match self.style {
            DriveStyle::Slotted => {
                let size = self.size / self.millimetre;
                sizes::SLOTTED
                    .iter()
                    .find(|(w, _)| (w - size).abs() <= 1e-6)
                    .map_or(0.19 * self.size, |(_, t)| t * self.millimetre)
            }
            DriveStyle::TorqSet => 0.2 * self.size,
            DriveStyle::Spanner => 0.4 * self.size,
            _ => 0.25 * self.size,
        })
    }

    /// Check the numbers and what the style allows.
    pub(super) fn validate(&self) -> Result<(), FastenerError> {
        positive("size", self.size)?;
        positive("millimetre", self.millimetre)?;
        if self.pin && !self.style.takes_pin() {
            return Err(FastenerError::InvalidDrive {
                style: self.style.spelling(),
                detail: "only hex and torx drives come with a centre pin".into(),
            });
        }
        let Some(width) = self.width else {
            return Ok(());
        };
        positive("width", width)?;
        let Some(meaning) = self.style.width_meaning() else {
            return Err(FastenerError::InvalidDrive {
                style: self.style.spelling(),
                detail: "this style is sized by its one dimension and takes no width".into(),
            });
        };
        // Wings wider than this close up the corners between them, and
        // spanner holes as wide as their spacing meet.
        let limit = match self.style {
            DriveStyle::TriWing | DriveStyle::TorqSet => 0.4 * self.size,
            _ => self.size,
        };
        if width >= limit {
            return Err(FastenerError::InvalidDrive {
                style: self.style.spelling(),
                detail: format!("the {meaning} is {width}, which must be under {limit}"),
            });
        }
        Ok(())
    }
}

fn named(table: &[(&str, f64)], key: &str) -> Option<f64> {
    table.iter().find(|(n, _)| *n == key).map(|(_, v)| *v)
}

pub(super) fn positive(field: &'static str, value: f64) -> Result<(), FastenerError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(FastenerError::InvalidSpec {
            field,
            value,
            requirement: "finite and > 0",
        })
    }
}
