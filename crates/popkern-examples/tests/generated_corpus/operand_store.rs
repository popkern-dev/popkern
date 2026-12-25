//! Built operands kept between scenes: `CORPUS_OPERANDS=<dir>` stores
//! each body the first scene to need it builds, and later scenes read it
//! back. The corpus has a few dozen operands and tens of thousands of
//! scenes; a box with curvature-continuous rounds takes longer to build
//! than most scenes to run. The directory belongs to one replay binary
//! (`tools/corpus-run.sh` makes one for each run): a body built by
//! another kernel must not be read.

use popkern_core::error::ValidationError;
use popkern_core::topology::BRep;

use super::cost;

/// The validated body `name`, read back when an earlier scene stored it.
pub fn stored(name: &str, build: impl FnOnce() -> BRep) -> BRep {
    let path = std::env::var_os("CORPUS_OPERANDS").map(|dir| {
        // At another resolution it is another body.
        let resolution = popkern_core::resolution::linear().to_bits();
        std::path::PathBuf::from(dir).join(format!("{name}-{resolution:x}.json"))
    });
    if let Some(text) = path.as_ref().and_then(|p| std::fs::read(p).ok()) {
        return serde_json::from_slice(&text).expect("a stored operand reads back");
    }
    let brep = cost::step("operand", build);
    let errors: Vec<ValidationError> = cost::step("operand validate", || brep.validate_all());
    assert!(errors.is_empty(), "operand {name}: {:?}", errors.first());
    if let Some(path) = path {
        let text = serde_json::to_vec(&brep).expect("an operand serialises");
        let back: BRep = serde_json::from_slice(&text).expect("an operand reads back");
        assert!(
            back.content_digest() == brep.content_digest(),
            "operand {name} read back as another body"
        );
        // Whole or not at all: other scenes read while this one writes.
        let part = path.with_extension(format!("{}", std::process::id()));
        std::fs::write(&part, text)
            .and_then(|()| std::fs::rename(&part, &path))
            .expect("store the operand");
    }
    brep
}
