//! A serde serializer that feeds a value's bits into the content digest.
//!
//! The digest first rendered values with `Debug`, which prints every
//! float exactly but costs a float formatting per number (13 ms on a
//! 446-face gear, against 0.3 ms for `validate()`). Serializing into the
//! hasher writes each primitive's bits instead, with a tag per value
//! kind and a length per sequence so different shapes never hash alike.
//! It is generic over every geometry type that derives `Serialize`, so a
//! field added to a curve or surface is covered without a list to keep.

use serde::ser::{self, Serialize};

/// Two 64-bit lanes mixing each word with different multipliers and
/// rotations: a 128-bit digest of accidental change (not adversarial
/// input), about a nanosecond a word. SipHash, twice, cost two to three
/// times a serving check on the gallery bodies.
pub(super) struct ContentHasher {
    a: u64,
    b: u64,
    words: u64,
}

const K1: u64 = 0x9e37_79b9_7f4a_7c15;
const K2: u64 = 0xc2b2_ae3d_27d4_eb4f;
const K3: u64 = 0x1656_67b1_9e37_79f9;

impl ContentHasher {
    pub(super) fn new() -> Self {
        Self {
            a: K1,
            b: K2,
            words: 0,
        }
    }

    fn word(&mut self, w: u64) {
        self.a = (self.a ^ w).wrapping_mul(K1).rotate_left(29);
        self.b = (self.b ^ w.rotate_left(32))
            .wrapping_mul(K2)
            .rotate_left(23)
            ^ self.a;
        self.words = self.words.wrapping_add(1);
    }

    pub(super) fn finish(&self) -> [u64; 2] {
        let avalanche = |mut x: u64| {
            x ^= x >> 33;
            x = x.wrapping_mul(K2);
            x ^= x >> 29;
            x = x.wrapping_mul(K3);
            x ^ (x >> 32)
        };
        [
            avalanche(self.a ^ self.words),
            avalanche(self.b.wrapping_add(self.words.wrapping_mul(K3))),
        ]
    }

    fn bytes(&mut self, tag: u8, data: &[u8]) {
        self.word(u64::from(tag));
        let (words, rest) = data.as_chunks::<8>();
        for w in words {
            self.word(u64::from_le_bytes(*w));
        }
        if !rest.is_empty() {
            let mut w = [0u8; 8];
            w[..rest.len()].copy_from_slice(rest);
            self.word(u64::from_le_bytes(w) ^ ((rest.len() as u64) << 56));
        }
    }

    pub(super) fn u64(&mut self, tag: u8, v: u64) {
        self.word(u64::from(tag) << 56 ^ K3);
        self.word(v);
    }

    /// Hash `value`; a serializer that cannot fail.
    pub(super) fn value<T: Serialize + ?Sized>(&mut self, value: &T) {
        // Every method below returns `Ok`.
        let _ = value.serialize(&mut *self);
    }
}

/// Never produced: hashing cannot fail.
#[derive(Debug)]
pub(super) struct Never;

impl std::fmt::Display for Never {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("content hashing cannot fail")
    }
}

impl std::error::Error for Never {}

impl ser::Error for Never {
    fn custom<T: std::fmt::Display>(_msg: T) -> Self {
        Never
    }
}

type R = Result<(), Never>;

impl ser::Serializer for &mut ContentHasher {
    type Ok = ();
    type Error = Never;
    type SerializeSeq = Self;
    type SerializeTuple = Self;
    type SerializeTupleStruct = Self;
    type SerializeTupleVariant = Self;
    type SerializeMap = Self;
    type SerializeStruct = Self;
    type SerializeStructVariant = Self;

    fn serialize_bool(self, v: bool) -> R {
        self.u64(1, u64::from(v));
        Ok(())
    }
    fn serialize_i8(self, v: i8) -> R {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i16(self, v: i16) -> R {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i32(self, v: i32) -> R {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i64(self, v: i64) -> R {
        self.bytes(2, &v.to_le_bytes());
        Ok(())
    }
    fn serialize_u8(self, v: u8) -> R {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u16(self, v: u16) -> R {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u32(self, v: u32) -> R {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u64(self, v: u64) -> R {
        self.u64(3, v);
        Ok(())
    }
    fn serialize_f32(self, v: f32) -> R {
        self.serialize_f64(f64::from(v))
    }
    fn serialize_f64(self, v: f64) -> R {
        self.u64(4, v.to_bits());
        Ok(())
    }
    fn serialize_char(self, v: char) -> R {
        self.u64(5, u64::from(v));
        Ok(())
    }
    fn serialize_str(self, v: &str) -> R {
        self.u64(6, v.len() as u64);
        self.bytes(6, v.as_bytes());
        Ok(())
    }
    fn serialize_bytes(self, v: &[u8]) -> R {
        self.u64(7, v.len() as u64);
        self.bytes(7, v);
        Ok(())
    }
    fn serialize_none(self) -> R {
        self.u64(8, 0);
        Ok(())
    }
    fn serialize_some<T: ?Sized + Serialize>(self, value: &T) -> R {
        self.u64(8, 1);
        value.serialize(self)
    }
    fn serialize_unit(self) -> R {
        self.u64(9, 0);
        Ok(())
    }
    fn serialize_unit_struct(self, _name: &'static str) -> R {
        self.serialize_unit()
    }
    fn serialize_unit_variant(self, _name: &'static str, index: u32, _variant: &'static str) -> R {
        self.u64(10, u64::from(index));
        Ok(())
    }
    fn serialize_newtype_struct<T: ?Sized + Serialize>(self, _name: &'static str, value: &T) -> R {
        value.serialize(self)
    }
    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _name: &'static str,
        index: u32,
        _variant: &'static str,
        value: &T,
    ) -> R {
        self.u64(11, u64::from(index));
        value.serialize(self)
    }
    fn serialize_seq(self, len: Option<usize>) -> Result<Self, Never> {
        // A sequence of unknown length is closed by its end marker.
        self.u64(12, len.map_or(u64::MAX, |n| n as u64));
        Ok(self)
    }
    fn serialize_tuple(self, len: usize) -> Result<Self, Never> {
        self.u64(13, len as u64);
        Ok(self)
    }
    fn serialize_tuple_struct(self, _name: &'static str, len: usize) -> Result<Self, Never> {
        self.serialize_tuple(len)
    }
    fn serialize_tuple_variant(
        self,
        _name: &'static str,
        index: u32,
        _variant: &'static str,
        len: usize,
    ) -> Result<Self, Never> {
        self.u64(11, u64::from(index));
        self.serialize_tuple(len)
    }
    fn serialize_map(self, len: Option<usize>) -> Result<Self, Never> {
        self.u64(14, len.map_or(u64::MAX, |n| n as u64));
        Ok(self)
    }
    fn serialize_struct(self, _name: &'static str, len: usize) -> Result<Self, Never> {
        self.u64(15, len as u64);
        Ok(self)
    }
    fn serialize_struct_variant(
        self,
        _name: &'static str,
        index: u32,
        _variant: &'static str,
        len: usize,
    ) -> Result<Self, Never> {
        self.u64(11, u64::from(index));
        self.serialize_struct("", len)
    }
}

macro_rules! compound {
    ($trait:ident, $method:ident $(, $key:ident)?) => {
        impl ser::$trait for &mut ContentHasher {
            type Ok = ();
            type Error = Never;
            fn $method<T: ?Sized + Serialize>(&mut self, $($key: &'static str,)? value: &T) -> R {
                value.serialize(&mut **self)
            }
            fn end(self) -> R {
                self.u64(16, 0);
                Ok(())
            }
        }
    };
}

compound!(SerializeSeq, serialize_element);
compound!(SerializeTuple, serialize_element);
compound!(SerializeTupleStruct, serialize_field);
compound!(SerializeTupleVariant, serialize_field);
compound!(SerializeStruct, serialize_field, _key);
compound!(SerializeStructVariant, serialize_field, _key);

impl ser::SerializeMap for &mut ContentHasher {
    type Ok = ();
    type Error = Never;
    fn serialize_key<T: ?Sized + Serialize>(&mut self, key: &T) -> R {
        key.serialize(&mut **self)
    }
    fn serialize_value<T: ?Sized + Serialize>(&mut self, value: &T) -> R {
        value.serialize(&mut **self)
    }
    fn end(self) -> R {
        self.u64(16, 0);
        Ok(())
    }
}
