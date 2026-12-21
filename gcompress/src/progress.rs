//! Progress of long steps: a progress bar when stderr is a terminal, styled as in gDecorate,
//! and otherwise a log line every 30 seconds, so a run logged to a file still shows how far it
//! has got.
//!
//! Nothing is shown unless a logger is installed at level Info or finer: the library used on
//! its own (e.g. from Python) stays silent. While a bar is on screen, log lines should be
//! written through [`suspend`], which clears the bar for the line and draws it again after.

use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};
use std::io::IsTerminal;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Interval between progress lines when stderr is not a terminal.
const LOG_EVERY: Duration = Duration::from_secs(30);

/// The bar on screen, if any.
static ACTIVE: Mutex<Option<ProgressBar>> = Mutex::new(None);

/// Run `f` with the progress bar on screen, if any, cleared: used to write log lines.
pub fn suspend<R>(f: impl FnOnce() -> R) -> R {
    let bar = ACTIVE.lock().unwrap_or_else(|e| e.into_inner()).clone();
    match bar {
        Some(b) => b.suspend(f),
        None => f(),
    }
}

/// A progress bar of `len` items with a message before it, as gDecorate draws them.
pub fn progress_bar_msg(len: u64) -> ProgressBar {
    let progress_bar = ProgressBar::new(len);
    progress_bar.set_style(
        ProgressStyle::default_bar()
            .template("[{msg}] [{elapsed_precise}] {bar:20.cyan/blue} {percent}% [{human_pos}/{human_len}] [Remaining: {eta}]")
            .expect("Invalid progress style."),
    );
    progress_bar
}

/// The same for `len` bytes.
pub fn progress_bar_bytes_msg(len: u64) -> ProgressBar {
    let progress_bar = ProgressBar::new(len);
    progress_bar.set_style(
        ProgressStyle::default_bar()
            .template("[{msg}] [{elapsed_precise}] {bar:20.cyan/blue} {percent}% [{bytes}/{total_bytes}] [Remaining: {eta}]")
            .expect("Invalid progress style."),
    );
    progress_bar
}

/// What is counted.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Unit {
    Items,
    Bytes,
}

enum Show {
    Nothing,
    Bar(ProgressBar),
    Log(Mutex<Instant>),
}

/// The progress of one step. Safe to advance from many threads at once.
pub struct Progress {
    show: Show,
    label: String,
    unit: Unit,
    len: u64,
    pos: AtomicU64,
    detail: Mutex<String>,
    start: Instant,
}

impl Progress {
    /// Progress of `label` over `len` items or bytes: a bar on a terminal, log lines otherwise,
    /// nothing if Info is not logged.
    pub fn new(label: &str, len: u64, unit: Unit) -> Progress {
        let show = if !log::log_enabled!(log::Level::Info) {
            Show::Nothing
        } else if std::io::stderr().is_terminal() {
            let bar = match unit {
                Unit::Items => progress_bar_msg(len),
                Unit::Bytes => progress_bar_bytes_msg(len),
            };
            bar.set_draw_target(ProgressDrawTarget::stderr());
            bar.set_message(label.to_string());
            *ACTIVE.lock().unwrap_or_else(|e| e.into_inner()) = Some(bar.clone());
            Show::Bar(bar)
        } else {
            Show::Log(Mutex::new(Instant::now()))
        };
        Progress { show, label: label.to_string(), unit, len, pos: AtomicU64::new(0), detail: Mutex::new(String::new()), start: Instant::now() }
    }

    /// Progress that shows nothing (for callers that were asked to be quiet).
    pub fn hidden() -> Progress {
        Progress { show: Show::Nothing, label: String::new(), unit: Unit::Items, len: 0, pos: AtomicU64::new(0), detail: Mutex::new(String::new()), start: Instant::now() }
    }

    /// Advance by `n`.
    pub fn inc(&self, n: u64) {
        let pos = self.pos.fetch_add(n, Ordering::Relaxed) + n;
        match &self.show {
            Show::Nothing => {}
            Show::Bar(bar) => bar.inc(n),
            Show::Log(last) => {
                let Ok(mut last) = last.try_lock() else { return };
                if last.elapsed() >= LOG_EVERY && pos < self.len {
                    *last = Instant::now();
                    drop(last);
                    self.log_line(pos);
                }
            }
        }
    }

    /// Set what is shown after the label, e.g. a rate; empty for nothing.
    pub fn set_detail(&self, detail: String) {
        match &self.show {
            Show::Nothing => {}
            Show::Bar(bar) => bar.set_message(if detail.is_empty() { self.label.clone() } else { format!("{}: {detail}", self.label) }),
            Show::Log(_) => *self.detail.lock().unwrap_or_else(|e| e.into_inner()) = detail,
        }
    }

    fn log_line(&self, pos: u64) {
        let el = self.start.elapsed();
        let frac = pos as f64 / self.len.max(1) as f64;
        let remaining = if frac > 0.0 { Duration::from_secs_f64(el.as_secs_f64() * (1.0 - frac) / frac) } else { Duration::ZERO };
        let detail = self.detail.lock().unwrap_or_else(|e| e.into_inner()).clone();
        let detail = if detail.is_empty() { String::new() } else { format!(", {detail}") };
        let (pos, len) = match self.unit {
            Unit::Items => (pos.to_string(), self.len.to_string()),
            Unit::Bytes => (format!("{:.2} GB", pos as f64 / 1e9), format!("{:.2} GB", self.len as f64 / 1e9)),
        };
        log::info!("{}: {pos}/{len} ({:.1}%){detail} [{}] [Remaining: {}]", self.label, frac * 100.0, hms(el), hms(remaining));
    }
}

impl Drop for Progress {
    fn drop(&mut self) {
        if let Show::Bar(bar) = &self.show {
            bar.finish_and_clear();
            let mut active = ACTIVE.lock().unwrap_or_else(|e| e.into_inner());
            *active = None;
        }
    }
}

/// `h:mm:ss`, as indicatif's `elapsed_precise`.
fn hms(d: Duration) -> String {
    let s = d.as_secs();
    format!("{:02}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60)
}

/// A warning from the library: logged when a logger is installed, else written to stderr as
/// before (the library used on its own, e.g. from Python, has no logger).
pub(crate) fn warn(msg: std::fmt::Arguments) {
    if log::log_enabled!(log::Level::Warn) {
        log::warn!("{msg}");
    } else {
        eprintln!("warning: {msg}");
    }
}

/// `n` with thousands separators: `commas(901341)` is `901,341`.
pub fn commas(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}
