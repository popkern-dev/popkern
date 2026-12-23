//! Scopes: the thread-local stack that collects emitted decisions.

use std::cell::RefCell;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{CoreDecision, DecisionDetail, DecisionLog, DecisionRecord, SCOPE_CAP};

#[path = "discard.rs"]
mod discard;
pub(crate) use discard::{Mark, Span, discard, mark};

/// One open scope on a thread's stack.
struct Scope {
    log: DecisionLog,
    /// Each record's place in the order this scope received them, which
    /// evicting a discarded one does not renumber.
    places: Vec<u64>,
    /// The next record's place.
    next: u64,
    /// Discarded records held.
    discarded: usize,
    /// The site of the first emission past the cap.
    overflow_site: Option<&'static str>,
    /// A `record` scope appends its records to the scope beneath it when
    /// it closes; a `capture` scope returns them and appends nowhere
    /// (a blocked rayon worker can run another task of the same stage
    /// above a suspended one, whose log must not receive them).
    passes_up: bool,
}

impl Scope {
    fn new(passes_up: bool) -> Self {
        Self {
            log: DecisionLog::default(),
            places: Vec::new(),
            next: 0,
            discarded: 0,
            overflow_site: None,
            passes_up,
        }
    }

    fn push(&mut self, record: DecisionRecord) {
        if self.log.records.len() >= SCOPE_CAP {
            self.evict_discarded();
        }
        if self.log.records.len() < SCOPE_CAP {
            self.discarded += usize::from(record.discarded);
            self.log.records.push(record);
            self.places.push(self.next);
            self.next += 1;
        } else {
            self.log.overflow += 1;
            self.overflow_site.get_or_insert(record.site);
        }
    }

    /// The scope's log, closed by one `Capped` record when it overflowed.
    fn close(mut self) -> DecisionLog {
        if let Some(site) = self.overflow_site {
            let dropped = self.log.overflow;
            self.log
                .records
                .push(DecisionRecord::new(CoreDecision::ScopeCapped {
                    site,
                    dropped,
                }));
        }
        self.log
    }
}

thread_local! {
    static STACK: RefCell<Vec<Scope>> = const { RefCell::new(Vec::new()) };
}

/// Emissions no scope received where one was expected: on a rayon
/// worker with no scope open while some scope is open in the process (a
/// parallel stage that forgot [`capture`]), or while the stack was
/// borrowed (an emission from a
/// `Drop` during unwinding). Process-wide; read by the corpus census.
static UNSCOPED: AtomicUsize = AtomicUsize::new(0);

/// Scopes open anywhere in the process (`record`, `capture` and
/// [`Recording`] alike). An emission on a rayon worker with no scope is a
/// forgotten `capture` only when someone is listening: with no scope
/// open anywhere, a caller running popkern on its own pool without
/// recording is not wrong.
static OPEN: AtomicUsize = AtomicUsize::new(0);

/// How many scopes are open on this thread.
#[cfg(test)]
pub(super) fn open_scopes() -> usize {
    STACK.with(|s| s.borrow().len())
}

/// How many emissions no scope received where one was expected.
pub fn unscoped_count() -> usize {
    UNSCOPED.load(Ordering::Relaxed)
}

/// Pops its scope if the closure unwinds, so a panic leaves no stale
/// scope on the thread.
struct Guard {
    depth: usize,
    armed: bool,
}

impl Guard {
    fn open(passes_up: bool) -> Self {
        let depth = STACK.with(|s| {
            let mut stack = s.borrow_mut();
            stack.push(Scope::new(passes_up));
            stack.len() - 1
        });
        OPEN.fetch_add(1, Ordering::Relaxed);
        Self { depth, armed: true }
    }

    /// Close the scope: its log, after passing a `record` scope's
    /// records to the scope beneath it.
    fn close(mut self) -> DecisionLog {
        self.armed = false;
        STACK.with(|s| {
            let mut stack = s.borrow_mut();
            stack.truncate(self.depth + 1);
            let Some(scope) = stack.pop() else {
                return DecisionLog::default();
            };
            let passes_up = scope.passes_up;
            let log = scope.close();
            if passes_up && let Some(parent) = stack.last_mut() {
                for r in &log.records {
                    parent.push(r.clone());
                }
            }
            log
        })
    }
}

impl Drop for Guard {
    fn drop(&mut self) {
        OPEN.fetch_sub(1, Ordering::Relaxed);
        if self.armed {
            let _ = STACK.try_with(|s| {
                if let Ok(mut stack) = s.try_borrow_mut() {
                    stack.truncate(self.depth);
                }
            });
        }
    }
}

/// A `record` scope opened and closed by a value instead of a closure:
/// open it with [`Recording::start`], read what it collected so far
/// with [`Recording::take`], and it closes when dropped, passing what
/// it still holds to the scope around it. For callers whose span of
/// work does not fit one closure (a test that runs several operations
/// and reads after each). It stays on the thread that opened it.
pub struct Recording {
    depth: usize,
    closed: bool,
    _not_send: std::marker::PhantomData<*const ()>,
}

impl Recording {
    /// Open a scope on this thread.
    pub fn start() -> Self {
        let depth = STACK.with(|s| {
            let mut stack = s.borrow_mut();
            stack.push(Scope::new(true));
            stack.len() - 1
        });
        OPEN.fetch_add(1, Ordering::Relaxed);
        Self {
            depth,
            closed: false,
            _not_send: std::marker::PhantomData,
        }
    }

    /// Close the scope as [`record`] does: its log, after passing its
    /// records to the scope around it. For a caller whose span of work
    /// (a feature's execution with early returns) does not fit one
    /// closure.
    pub fn finish(mut self) -> DecisionLog {
        self.closed = true;
        OPEN.fetch_sub(1, Ordering::Relaxed);
        STACK.with(|s| {
            let mut stack = s.borrow_mut();
            if stack.len() <= self.depth {
                return DecisionLog::default();
            }
            stack.truncate(self.depth + 1);
            let Some(scope) = stack.pop() else {
                return DecisionLog::default();
            };
            let log = scope.close();
            if let Some(parent) = stack.last_mut() {
                for r in &log.records {
                    parent.push(r.clone());
                }
            }
            log
        })
    }

    /// The decisions collected since the scope opened or since the last
    /// `take`, in order, left in the scope.
    pub fn log(&self) -> DecisionLog {
        STACK.with(|s| {
            s.borrow()
                .get(self.depth)
                .map(|scope| scope.log.clone())
                .unwrap_or_default()
        })
    }

    /// The decisions collected since the scope opened or since the last
    /// `take`, in order; the scope stays open. Empty when the scope was
    /// already closed by an outer one.
    pub fn take(&mut self) -> DecisionLog {
        STACK.with(|s| {
            let mut stack = s.borrow_mut();
            match stack.get_mut(self.depth) {
                Some(scope) => {
                    let taken = std::mem::replace(scope, Scope::new(true));
                    taken.close()
                }
                None => DecisionLog::default(),
            }
        })
    }
}

impl Drop for Recording {
    fn drop(&mut self) {
        if self.closed {
            return;
        }
        OPEN.fetch_sub(1, Ordering::Relaxed);
        let _ = STACK.try_with(|s| {
            let Ok(mut stack) = s.try_borrow_mut() else {
                return;
            };
            if stack.len() <= self.depth {
                return;
            }
            stack.truncate(self.depth + 1);
            if let Some(scope) = stack.pop() {
                let log = scope.close();
                if let Some(parent) = stack.last_mut() {
                    for r in log.records {
                        parent.push(r);
                    }
                }
            }
        });
    }
}

/// Run `f` and collect every decision it made: on this thread, and in
/// work it handed to other threads through [`capture`] and [`extend`].
/// When this scope closes inside another `record` scope, the outer one
/// receives the same records.
pub fn record<T>(f: impl FnOnce() -> T) -> (T, DecisionLog) {
    let guard = Guard::open(true);
    let value = f();
    (value, guard.close())
}

/// Run one piece of handed-off work (a rayon task, a spawned worker's
/// body) in its own scope and return its log, appended nowhere: the
/// thread that handed the work off places it with [`extend`].
pub fn capture<T>(f: impl FnOnce() -> T) -> (T, DecisionLog) {
    let guard = Guard::open(false);
    let value = f();
    (value, guard.close())
}

/// Append a captured log to this thread's innermost scope (call once
/// per task, in input order). With no scope open nobody is listening
/// and the log is dropped.
pub fn extend(log: DecisionLog) {
    STACK.with(|s| {
        if let Some(scope) = s.borrow_mut().last_mut() {
            for r in log.records {
                scope.push(r);
            }
        }
    });
}

/// Place the logs of handed-off work in input order and return the
/// values: `items` as a parallel map's ordered `collect` of
/// [`capture`] results.
pub fn extend_each<T>(items: Vec<(T, DecisionLog)>) -> Vec<T> {
    items
        .into_iter()
        .map(|(value, log)| {
            extend(log);
            value
        })
        .collect()
}

/// Emit one decision: rendered to the shadow file when one is named,
/// and appended to this thread's innermost scope when one is open.
///
/// A fallback is a step of a ladder's climb and is written by it
/// ([`crate::attempt::Climb::fell_back`]); one emitted here is a bug, and
/// a debug build stops.
pub fn emit(detail: impl DecisionDetail) {
    debug_assert!(
        !matches!(detail.kind(), super::DecisionKind::FellBack { .. }),
        "{}: a fallback is written by the climb that took it",
        detail.site()
    );
    announce(&detail);
    let site = detail.site();
    let mut detail = Some(detail);
    deliver(site, || detail.take().map(DecisionRecord::new));
}

/// Emit the decision a rung's decline was recorded as, by the climb of
/// `ladder` that closed it.
pub(crate) fn emit_of_climb(detail: Arc<dyn DecisionDetail>, ladder: &'static str) {
    announce(&*detail);
    deliver(detail.site(), || {
        Some(DecisionRecord {
            ladder: Some(ladder),
            ..DecisionRecord::of(Arc::clone(&detail))
        })
    });
}

/// Render an emission to the shadow file and the `undecided` trace.
fn announce(detail: &dyn DecisionDetail) {
    if crate::trace::shadow_log_enabled() {
        crate::trace::shadow_line(&detail.render());
    }
    if detail.kind() == super::DecisionKind::Undecided && crate::trace::trace_enabled("undecided") {
        eprintln!("[undecided] {}", detail.render());
    }
}

/// Hand a record to this thread's innermost scope, made only when one is
/// open.
fn deliver(site: &'static str, mut make: impl FnMut() -> Option<DecisionRecord>) {
    let received = STACK
        .try_with(|s| match s.try_borrow_mut() {
            Ok(mut stack) => match stack.last_mut() {
                Some(scope) => {
                    if let Some(record) = make() {
                        scope.push(record);
                    }
                    Reception::Received
                }
                None => Reception::NoScope,
            },
            Err(_) => Reception::Busy,
        })
        .unwrap_or(Reception::Busy);
    match received {
        Reception::Received => {}
        Reception::Busy => {
            UNSCOPED.fetch_add(1, Ordering::Relaxed);
        }
        Reception::NoScope => {
            if forgotten_capture(on_parallel_worker(), OPEN.load(Ordering::Relaxed)) {
                UNSCOPED.fetch_add(1, Ordering::Relaxed);
                #[cfg(debug_assertions)]
                panic!(
                    "decision {site} emitted on a rayon worker with no scope: \
                     the parallel stage must run its tasks in decision::capture"
                );
                #[cfg(not(debug_assertions))]
                let _ = site;
            }
        }
    }
}

/// An emission no scope received is a forgotten [`capture`] when it ran
/// on a rayon worker while some scope is open in the process: someone is
/// listening and the record went astray. With no scope open anywhere, a
/// caller running popkern on its own pool without recording loses
/// nothing. The count is process-wide, so a process running recorded and
/// unrecorded work at once on separate pools trips it too (debug builds
/// only); library code hands off only through `capture`
/// (`decision_handoffs.txt`), and a caller on its own pool that records
/// runs its work in `capture` inside the pool.
pub(super) fn forgotten_capture(on_worker: bool, open_scopes: usize) -> bool {
    on_worker && open_scopes > 0
}

enum Reception {
    Received,
    NoScope,
    Busy,
}

/// Whether this thread is a rayon worker (a parallel stage's task runs
/// here, out of sight of the scope of the thread that started it).
fn on_parallel_worker() -> bool {
    #[cfg(feature = "parallel")]
    {
        rayon::current_thread_index().is_some()
    }
    #[cfg(not(feature = "parallel"))]
    {
        false
    }
}
