//! Temporary files to remove when the process is stopped by Ctrl-C, SIGTERM or SIGHUP.
//!
//! [`on_signals`] starts one thread that waits for those signals. When one arrives, that thread
//! removes the files registered with [`register`] and exits with status 128 + the signal number.
//! A library user that never calls [`on_signals`] keeps its own signal handling; [`register`]
//! then costs a lock and a set insertion.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

static PENDING: Mutex<BTreeSet<PathBuf>> = Mutex::new(BTreeSet::new());

/// A registered temporary file: removed by the signal thread until this is dropped.
#[must_use]
pub struct TempFile(PathBuf);

/// Register `path` as a temporary file until the returned guard is dropped (after the file is
/// renamed or removed).
pub fn register(path: &Path) -> TempFile {
    PENDING.lock().unwrap_or_else(|e| e.into_inner()).insert(path.to_path_buf());
    TempFile(path.to_path_buf())
}

impl Drop for TempFile {
    fn drop(&mut self) {
        PENDING.lock().unwrap_or_else(|e| e.into_inner()).remove(&self.0);
    }
}

/// Remove the registered files on SIGINT, SIGTERM and SIGHUP, then exit with 128 + the signal.
/// The command-line tool calls it first thing; a library user keeps its own signal handling.
#[cfg(unix)]
pub fn on_signals() {
    use signal_hook::consts::{SIGHUP, SIGINT, SIGTERM};
    let Ok(mut signals) = signal_hook::iterator::Signals::new([SIGINT, SIGTERM, SIGHUP]) else { return };
    let _ = std::thread::Builder::new().name("gcompress-signals".into()).spawn(move || {
        if let Some(sig) = signals.forever().next() {
            let paths = std::mem::take(&mut *PENDING.lock().unwrap_or_else(|e| e.into_inner()));
            for p in &paths {
                let _ = std::fs::remove_file(p);
            }
            if !paths.is_empty() {
                eprintln!("Stopped by signal {sig}; removed {} temporary file{}.", paths.len(), if paths.len() == 1 { "" } else { "s" });
            }
            std::process::exit(128 + sig);
        }
    });
}

#[cfg(not(unix))]
pub fn on_signals() {}
