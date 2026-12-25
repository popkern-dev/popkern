//! Rungs a test makes decline, so a rung no known scene reaches can be
//! run. Like a disabled mechanism ([`crate::mechanism`]) this exists only
//! under `negative-controls`, never in the public API of a release build.

use super::Rung;

#[cfg(any(test, feature = "negative-controls"))]
static FORCED: std::sync::RwLock<&'static [(&'static str, &'static str)]> =
    std::sync::RwLock::new(&[]);

/// Whether any rung is forced: read first, as a rung asked millions of
/// times would otherwise queue for the list.
#[cfg(any(test, feature = "negative-controls"))]
static ANY: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Whether a test forces `rung` to decline.
#[inline]
pub(crate) fn is_forced<R: Rung>(rung: R) -> bool {
    #[cfg(any(test, feature = "negative-controls"))]
    {
        if !ANY.load(std::sync::atomic::Ordering::Acquire) {
            return false;
        }
        FORCED
            .read()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .iter()
            .any(|(ladder, name)| *ladder == R::LADDER && *name == rung.name())
    }
    #[cfg(not(any(test, feature = "negative-controls")))]
    {
        let _ = rung;
        false
    }
}

/// Run `f` with each `(ladder, rung)` named declining wherever it is
/// climbed, on every thread, then restore them (also when `f` panics).
/// Controls in one process run one at a time.
#[cfg(any(test, feature = "negative-controls"))]
pub fn with_forced_decline<T>(
    rungs: &'static [(&'static str, &'static str)],
    f: impl FnOnce() -> T,
) -> T {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    fn set(rungs: &'static [(&'static str, &'static str)]) {
        *FORCED
            .write()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = rungs;
        ANY.store(!rungs.is_empty(), std::sync::atomic::Ordering::Release);
    }
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            set(&[]);
        }
    }
    let _guard = LOCK
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let _restore = Restore;
    set(rungs);
    f()
}
