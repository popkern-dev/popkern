//! The operands a model's booleans were given, written down so each
//! can be run again by itself and compared with another kernel
//! (`popkern-examples/examples/real_boolean.rs`).

use popkern_core::topology::BRep;
use std::hash::{DefaultHasher, Hash, Hasher};

use crate::error::BoolOperation;

/// With `POPKERN_BOOLEAN_OPERANDS=<dir>`, write the operands of every
/// two-body boolean to `<dir>` as JSON (`{op, a, b}`), one file for each
/// different pair. An observation: nothing reads it back here.
pub(crate) fn record(op: BoolOperation, a: &BRep, b: &BRep) {
    let Some(dir) = std::env::var_os("POPKERN_BOOLEAN_OPERANDS") else {
        return;
    };
    let body = serde_json::json!({ "op": format!("{op:?}"), "a": a, "b": b }).to_string();
    let mut hasher = DefaultHasher::new();
    body.hash(&mut hasher);
    let name = format!("{:016x}.json", hasher.finish());
    let path = std::path::Path::new(&dir).join(name);
    if !path.exists()
        && let Err(e) = std::fs::write(&path, body)
    {
        eprintln!("[operands] {}: {e}", path.display());
    }
}
