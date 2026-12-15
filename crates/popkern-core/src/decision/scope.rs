//! Scopes: the thread-local stack that collects emitted decisions.

use std::cell::RefCell;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{CoreDecision, DecisionDetail, DecisionLog, DecisionRecord, SCOPE_CAP};

/// One open scope on a thread's stack.
struct Scope {
    log: DecisionLog,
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
            overflow_site: None,
            passes_up,
        }
    }

    fn push(&mut self, record: DecisionRecord) {
        if self.log.records.len() < SCOPE_CAP {
            self.log.records.push(record);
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
/// worker with no scope open (a parallel stage that forgot
/// [`capture`]), or while the stack was borrowed (an emission from a
/// `Drop` during unwinding). Process-wide; read by the corpus census.
static UNSCOPED: AtomicUsize = AtomicUsize::new(0);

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
        if self.armed {
            let _ = STACK.try_with(|s| {
                if let Ok(mut stack) = s.try_borrow_mut() {
                    stack.truncate(self.depth);
                }
            });
        }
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
pub fn emit(detail: impl DecisionDetail) {
    if crate::trace::shadow_log_enabled() {
        crate::trace::shadow_line(&detail.render());
    }
    if detail.kind() == super::DecisionKind::Undecided && crate::trace::trace_enabled("undecided") {
        eprintln!("[undecided] {}", detail.render());
    }
    let mut detail = Some(detail);
    let received = STACK
        .try_with(|s| match s.try_borrow_mut() {
            Ok(mut stack) => match stack.last_mut() {
                Some(scope) => {
                    if let Some(d) = detail.take() {
                        scope.push(DecisionRecord::new(d));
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
            if on_parallel_worker() {
                UNSCOPED.fetch_add(1, Ordering::Relaxed);
                #[cfg(debug_assertions)]
                if let Some(d) = &detail {
                    panic!(
                        "decision {} emitted on a rayon worker with no scope: \
                         the parallel stage must run its tasks in decision::capture",
                        d.site()
                    );
                }
            }
        }
    }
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
