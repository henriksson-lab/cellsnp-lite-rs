//! A fixed-size pool of worker threads (`thpool.c`).

use std::collections::VecDeque;
use std::io;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::thread::JoinHandle;

type Job = Box<dyn FnOnce() + Send>;

#[derive(Default)]
struct State {
    jobs: VecDeque<Job>,
    working: usize,
    shutdown: bool,
}

#[derive(Default)]
struct Shared {
    state: Mutex<State>,
    has_jobs: Condvar,
    all_idle: Condvar,
}

impl Shared {
    fn lock(&self) -> MutexGuard<'_, State> {
        // Jobs run outside of the lock, so the state is valid even if poisoned.
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn work(&self) {
        let mut st = self.lock();
        loop {
            if let Some(job) = st.jobs.pop_front() {
                st.working += 1;
                drop(st);
                // A panicking job must neither kill the worker nor block
                // thpool_wait; its owner notices the missing result.
                let _ = catch_unwind(AssertUnwindSafe(job));
                st = self.lock();
                st.working -= 1;
                if st.working == 0 && st.jobs.is_empty() {
                    self.all_idle.notify_all();
                }
            } else if st.shutdown {
                return;
            } else {
                st = self.has_jobs.wait(st).unwrap_or_else(|e| e.into_inner());
            }
        }
    }
}

pub struct threadpool {
    shared: Arc<Shared>,
    threads: Vec<JoinHandle<()>>,
}

impl std::fmt::Debug for threadpool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("threadpool")
            .field("threads", &self.threads.len())
            .finish()
    }
}

/// Starts `num_threads` workers (at least one).
pub fn thpool_init(num_threads: i32) -> io::Result<threadpool> {
    let mut pool = threadpool {
        shared: Arc::default(),
        threads: Vec::new(),
    };
    for id in 0..num_threads.max(1) {
        let shared = pool.shared.clone();
        // On failure, dropping `pool` stops the threads started so far.
        pool.threads.push(
            std::thread::Builder::new()
                .name(format!("thread-pool-{id}"))
                .spawn(move || shared.work())?,
        );
    }
    Ok(pool)
}

/// Queues a job; jobs start in the order in which they were added.
pub fn thpool_add_work<F: FnOnce() + Send + 'static>(pool: &threadpool, job: F) {
    pool.shared.lock().jobs.push_back(Box::new(job));
    pool.shared.has_jobs.notify_one();
}

/// Blocks until all queued jobs have finished.
pub fn thpool_wait(pool: &threadpool) {
    let mut st = pool.shared.lock();
    while st.working > 0 || !st.jobs.is_empty() {
        st = pool
            .shared
            .all_idle
            .wait(st)
            .unwrap_or_else(|e| e.into_inner());
    }
}

pub fn thpool_num_threads_working(pool: &threadpool) -> i32 {
    pool.shared.lock().working as i32
}

/// Finishes the queued jobs and joins all workers.
pub fn thpool_destroy(pool: threadpool) {
    drop(pool)
}

impl Drop for threadpool {
    fn drop(&mut self) {
        self.shared.lock().shutdown = true;
        self.shared.has_jobs.notify_all();
        for t in self.threads.drain(..) {
            let _ = t.join();
        }
    }
}
